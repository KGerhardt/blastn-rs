//! FASTA/FASTQ reader used for all sequence input. Records are kept as
//! needletail returns them, line structure included, so that each caller
//! can apply its own rules. Input that does not parse is refused.

use std::path::Path;

/// A record's definition line (without `>`) and its data lines, with line
/// breaks and any trailing `\r` removed.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RawRecord {
    pub defline: Vec<u8>,
    pub lines: Vec<Vec<u8>>,
}

fn collect<'a>(mut r: Box<dyn needletail::FastxReader + 'a>, what: &str) -> Result<Vec<RawRecord>, String> {
    let mut out = Vec::new();
    while let Some(rec) = r.next() {
        out.push(raw(&rec.map_err(|e| malformed(what, e))?));
    }
    Ok(out)
}

fn raw(rec: &needletail::parser::SequenceRecord) -> RawRecord {
    raw_parts(rec.id(), &rec.raw_seq())
}

fn raw_parts(id: &[u8], seq: &[u8]) -> RawRecord {
    RawRecord { defline: id.to_vec(), lines: lines(seq).map(|l| l.to_vec()).collect() }
}

/// Splits sequence bytes into lines as in [`RawRecord::lines`].
pub fn lines(seq: &[u8]) -> impl Iterator<Item = &[u8]> {
    let none = seq.is_empty();
    seq.split(|&b| b == b'\n').filter(move |_| !none).map(|l| l.strip_suffix(b"\r").unwrap_or(l))
}

/// Reads a FASTA/FASTQ file or standard input one record at a time. Memory
/// is needletail's buffer, which grows to the longest record.
pub struct RawStream {
    what: String,
    r: Option<Box<dyn needletail::FastxReader>>,
    /// Bytes of the `>` line added in front of bare input; subtracted from
    /// record offsets so they still index the real input.
    shift: u64,
}

/// The line put in front of a query or subject that has no definition line.
/// An empty definition line reads as BLAST's `Query_N` / `Subject_N`.
const BARE_DEFLINE: &[u8] = b">\n";

/// True when FASTA text does not start with a definition line: its first
/// non-white byte is neither `>` nor FASTQ's `@`. NCBI's query and subject
/// readers (CFastaReader) take such text as one sequence with no
/// definition line, numbered like an empty one (`Query_1`); makeblastdb
/// refuses it. Compressed input is never bare, so the reader still
/// recognises it.
pub fn is_bare(head: &[u8]) -> bool {
    const MAGIC: [&[u8]; 4] = [b"\x1f\x8b", b"BZh", b"\xfd7zXZ", b"\x28\xb5\x2f\xfd"];
    if MAGIC.iter().any(|m| head.starts_with(m)) {
        return false;
    }
    matches!(head.iter().find(|b| !b.is_ascii_whitespace()), Some(&c) if c != b'>' && c != b'@')
}

impl RawStream {
    /// Opens `path`, or standard input for `-`. Empty input has no records.
    pub fn open(path: &str) -> Result<RawStream, String> {
        let (what, src): (String, Box<dyn std::io::Read + Send>) = if path == "-" {
            ("the input".into(), Box::new(std::io::stdin()))
        } else {
            let f = std::fs::File::open(path).map_err(|e| format!("{path}: {e}"))?;
            (path.to_string(), Box::new(f))
        };
        RawStream::from_reader(src, &what)
    }

    /// [`Self::open`] for a query: text without a definition line is read
    /// as one sequence, as BLAST does ([`is_bare`]).
    pub fn open_query(path: &str) -> Result<RawStream, String> {
        let (what, src): (String, Box<dyn std::io::Read + Send>) = if path == "-" {
            ("the input".into(), Box::new(std::io::stdin()))
        } else {
            let f = std::fs::File::open(path).map_err(|e| format!("{path}: {e}"))?;
            (path.to_string(), Box::new(f))
        };
        RawStream::make(src, &what, true)
    }

    /// Reads from `src`; `what` names it in error messages.
    pub fn from_reader(src: Box<dyn std::io::Read + Send>, what: &str) -> Result<RawStream, String> {
        RawStream::make(src, what, false)
    }

    /// [`Self::from_reader`] for a query, as [`Self::open_query`].
    pub fn from_reader_query(src: Box<dyn std::io::Read + Send>, what: &str) -> Result<RawStream, String> {
        RawStream::make(src, what, true)
    }

    fn make(src: Box<dyn std::io::Read + Send>, what: &str, bare_ok: bool) -> Result<RawStream, String> {
        use std::io::{BufRead, Read};
        let what = what.to_string();
        let mut b = std::io::BufReader::with_capacity(1 << 16, src);
        let head = b.fill_buf().map_err(|e| format!("{what}: {e}"))?;
        if head.is_empty() {
            return Ok(RawStream { what, r: None, shift: 0 });
        }
        if bare_ok && is_bare(head) {
            let src = std::io::Cursor::new(BARE_DEFLINE).chain(b);
            let r = needletail::parse_fastx_reader(src).map_err(|e| malformed(&what, e))?;
            return Ok(RawStream { what, r: Some(r), shift: BARE_DEFLINE.len() as u64 });
        }
        let r = needletail::parse_fastx_reader(b).map_err(|e| malformed(&what, e))?;
        Ok(RawStream { what, r: Some(r), shift: 0 })
    }

    pub fn next_record(&mut self) -> Option<Result<RawRecord, String>> {
        self.next_with(|id, seq| raw_parts(id, seq))
    }

    /// Calls `f` on the next record's definition line and raw sequence
    /// bytes (line breaks included) without copying them.
    pub fn next_with<T>(&mut self, f: impl FnOnce(&[u8], &[u8]) -> T) -> Option<Result<T, String>> {
        self.next_at(|_, id, seq| f(id, seq))
    }

    /// Like [`Self::next_with`], also passing the offset of the record's
    /// `>` in the (decompressed) input.
    pub fn next_at<T>(&mut self, f: impl FnOnce(u64, &[u8], &[u8]) -> T) -> Option<Result<T, String>> {
        let r = self.r.as_mut()?;
        let rec = r.next()?;
        let shift = self.shift;
        Some(rec.map(|x| f(x.position().byte().saturating_sub(shift), x.id(), &x.raw_seq()))
                .map_err(|e| malformed(&self.what, e)))
    }
}

fn malformed(what: &str, e: impl std::fmt::Display) -> String {
    format!("{what} is not valid FASTA/FASTQ ({e}). Please fix the input and try again.")
}

/// Reads all records of a FASTA file, compressed or not. The file is read
/// whole first so that pipes, FIFOs and /dev/stdin behave like files.
pub fn read_file(path: &Path) -> Result<Vec<RawRecord>, String> {
    let b = std::fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?;
    read_named(&b, &path.display().to_string())
}

/// Reads all records from FASTA text.
pub fn read_bytes(text: &[u8]) -> Result<Vec<RawRecord>, String> {
    read_named(text, "the input")
}

/// [`read_file`] for a query or subject: text without a definition line is
/// read as one sequence ([`is_bare`]).
pub fn read_file_bare(path: &Path) -> Result<Vec<RawRecord>, String> {
    let b = std::fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?;
    read_named_bare(&b, &path.display().to_string())
}

/// [`read_bytes`] for a query or subject, as [`read_file_bare`].
pub fn read_bytes_bare(text: &[u8]) -> Result<Vec<RawRecord>, String> {
    read_named_bare(text, "the input")
}

fn read_named_bare(text: &[u8], what: &str) -> Result<Vec<RawRecord>, String> {
    if !is_bare(text) {
        return read_named(text, what);
    }
    let mut t = Vec::with_capacity(text.len() + BARE_DEFLINE.len());
    t.extend_from_slice(BARE_DEFLINE);
    t.extend_from_slice(text);
    read_named(&t, what)
}

fn read_named(text: &[u8], what: &str) -> Result<Vec<RawRecord>, String> {
    if text.is_empty() {
        return Ok(Vec::new());
    }
    collect(needletail::parse_fastx_reader(text).map_err(|e| malformed(what, e))?, what)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn keeps_lines() {
        let r = read_bytes(b">s1 t\nACGT\nac;x\n; c\nGG\n>?20\nTT\n>e\n>crlf\r\nAC\r\nGT\r\n").unwrap();
        let ids: Vec<&[u8]> = r.iter().map(|x| &x.defline[..]).collect();
        assert_eq!(ids, vec![&b"s1 t"[..], b"?20", b"e", b"crlf"]);
        assert_eq!(r[0].lines, vec![b"ACGT".to_vec(), b"ac;x".to_vec(), b"; c".to_vec(), b"GG".to_vec()]);
        assert!(r[2].lines.is_empty());
        assert_eq!(r[3].lines, vec![b"AC".to_vec(), b"GT".to_vec()]);
    }

    #[test]
    fn bare_query_is_one_record() {
        let r = read_bytes_bare(b"\n\n  ACGT \n\tgg\n>x\nTT\n").unwrap();
        assert_eq!(r.len(), 2);
        assert_eq!(r[0].defline, b"");
        assert_eq!(r[0].lines, vec![b"".to_vec(), b"".to_vec(), b"  ACGT ".to_vec(), b"\tgg".to_vec()]);
        assert_eq!(r[1].defline, b"x");
        // Not bare: deflines, FASTQ, compressed input; the strict reader
        // still refuses bare text.
        assert!(!is_bare(b"\n >x\nAC") && !is_bare(b"@r\nAC\n+\nII\n") && !is_bare(b"\x1f\x8b\x08"));
        assert!(!is_bare(b"") && !is_bare(b" \n\t"));
        assert!(read_bytes(b"ACGT\n").is_err());
    }

    #[test]
    fn bare_stream_offsets_index_the_input() {
        let text = b"ACGT\nAC\n>b\nGG\n";
        let mut s = RawStream::from_reader_query(Box::new(std::io::Cursor::new(text.to_vec())), "t").unwrap();
        let a = s.next_at(|at, id, _| (at, id.to_vec())).unwrap().unwrap();
        let b = s.next_at(|at, id, _| (at, id.to_vec())).unwrap().unwrap();
        assert_eq!(a, (0, b"".to_vec()));
        assert_eq!(b, (8, b"b".to_vec()));
        assert_eq!(text[8], b'>');
        assert!(RawStream::from_reader(Box::new(std::io::Cursor::new(text.to_vec())), "t").is_err());
    }

    #[test]
    fn malformed_input_says_fix_it() {
        let e = read_bytes(b"ACGT\n").unwrap_err();
        assert!(e.contains("not valid FASTA/FASTQ") && e.contains("fix the input"), "{e}");
    }
}
