//! The one FASTA/FASTQ reader (docs/blastn_plan.md, "Design rules"; input
//! it cannot parse is refused, docs/decisions.md): records as
//! `needletail` emits them, with their line structure kept, for the per-use
//! transforms (BLAST queries and subjects: [`crate::subjects`]; later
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
        let rec = rec.map_err(|e| malformed(what, e))?;
        let lines = if rec.raw_seq().is_empty() {
            Vec::new()
        } else {
            rec.raw_seq()
                .split(|&b| b == b'\n')
                .map(|l| l.strip_suffix(b"\r").unwrap_or(l).to_vec())
                .collect()
        };
        out.push(RawRecord { defline: rec.id().to_vec(), lines });
    }
    Ok(out)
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
