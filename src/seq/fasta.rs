//! The one FASTA/FASTQ reader (docs/plan.md, "Design rules"; input
//! it cannot parse is refused, docs/decisions.md): records as
//! `needletail` emits them, with their line structure kept, for the per-use
//! transforms (BLAST queries and subjects: [`crate::db::subjects`]; later
//! makeblastdb input) to apply their own rules to.

use std::path::Path;

/// One record: the definition line (without `>`) and its data lines as
/// read (line breaks removed, a trailing `\r` removed).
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

/// One record as [`RawRecord`] keeps it.
fn raw(rec: &needletail::parser::SequenceRecord) -> RawRecord {
    raw_parts(rec.id(), &rec.raw_seq())
}

fn raw_parts(id: &[u8], seq: &[u8]) -> RawRecord {
    RawRecord { defline: id.to_vec(), lines: lines(seq).map(|l| l.to_vec()).collect() }
}

/// A record's sequence lines as [`RawRecord::lines`] holds them (none for
/// an empty sequence; a trailing `\r` removed).
pub fn lines(seq: &[u8]) -> impl Iterator<Item = &[u8]> {
    let none = seq.is_empty();
    seq.split(|&b| b == b'\n').filter(move |_| !none).map(|l| l.strip_suffix(b"\r").unwrap_or(l))
}

/// A FASTA/FASTQ file (or standard input, `-`) read one record at a time
/// ([`read_file`]'s records, in order, without holding the file): the
/// parser's buffer (needletail's, 64 kB, grown to the longest record).
pub struct RawStream {
    what: String,
    r: Option<Box<dyn needletail::FastxReader>>,
}

impl RawStream {
    /// Opens `path` (`-`: standard input); an empty input has no records.
    pub fn open(path: &str) -> Result<RawStream, String> {
        let (what, src): (String, Box<dyn std::io::Read + Send>) = if path == "-" {
            ("the input".into(), Box::new(std::io::stdin()))
        } else {
            let f = std::fs::File::open(path).map_err(|e| format!("{path}: {e}"))?;
            (path.to_string(), Box::new(f))
        };
        RawStream::from_reader(src, &what)
    }

    /// Records from `src` (`what`: its name in messages).
    pub fn from_reader(src: Box<dyn std::io::Read + Send>, what: &str) -> Result<RawStream, String> {
        use std::io::BufRead;
        let what = what.to_string();
        let mut b = std::io::BufReader::with_capacity(1 << 16, src);
        if b.fill_buf().map_err(|e| format!("{what}: {e}"))?.is_empty() {
            return Ok(RawStream { what, r: None });
        }
        let r = needletail::parse_fastx_reader(b).map_err(|e| malformed(&what, e))?;
        Ok(RawStream { what, r: Some(r) })
    }

    /// The next record, or `None` at the end.
    pub fn next_record(&mut self) -> Option<Result<RawRecord, String>> {
        self.next_with(|id, seq| raw_parts(id, seq))
    }

    /// `f` on the next record as the parser holds it (its definition line
    /// without `>`, and its sequence bytes with their line breaks), no
    /// copy made; `None` at the end.
    pub fn next_with<T>(&mut self, f: impl FnOnce(&[u8], &[u8]) -> T) -> Option<Result<T, String>> {
        self.next_at(|_, id, seq| f(id, seq))
    }

    /// [`Self::next_with`], also given the record's first byte's offset in
    /// the input (its `>`; in the decompressed stream for a compressed one).
    pub fn next_at<T>(&mut self, f: impl FnOnce(u64, &[u8], &[u8]) -> T) -> Option<Result<T, String>> {
        let r = self.r.as_mut()?;
        let rec = r.next()?;
        Some(rec.map(|x| f(x.position().byte(), x.id(), &x.raw_seq())).map_err(|e| malformed(&self.what, e)))
    }
}

/// A parse error: malformed input is the user's to fix.
fn malformed(what: &str, e: impl std::fmt::Display) -> String {
    format!("{what} is not valid FASTA/FASTQ ({e}). Please fix the input and try again.")
}

/// Every record of a FASTA file (compressed files are read too). Read
/// whole first, so pipes, FIFOs and `/dev/stdin` work like regular files.
pub fn read_file(path: &Path) -> Result<Vec<RawRecord>, String> {
    let b = std::fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?;
    read_named(&b, &path.display().to_string())
}

/// Every record of FASTA text.
pub fn read_bytes(text: &[u8]) -> Result<Vec<RawRecord>, String> {
    read_named(text, "the input")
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
    fn malformed_input_says_fix_it() {
        let e = read_bytes(b"ACGT\n").unwrap_err();
        assert!(e.contains("not valid FASTA/FASTQ") && e.contains("fix the input"), "{e}");
    }
}
