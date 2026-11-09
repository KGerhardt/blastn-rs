//! The one FASTA reader (docs/blastn_plan.md, "Design rules"): records as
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

fn collect<'a>(mut r: Box<dyn needletail::FastxReader + 'a>) -> Result<Vec<RawRecord>, String> {
    let mut out = Vec::new();
    while let Some(rec) = r.next() {
        let rec = rec.map_err(|e| e.to_string())?;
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

/// Every record of a FASTA file (compressed files are read too).
pub fn read_file(path: &Path) -> Result<Vec<RawRecord>, String> {
    if std::fs::metadata(path).map_err(|e| format!("{}: {e}", path.display()))?.len() == 0 {
        return Ok(Vec::new());
    }
    collect(needletail::parse_fastx_file(path).map_err(|e| format!("{}: {e}", path.display()))?)
}

/// Every record of FASTA text.
pub fn read_bytes(text: &[u8]) -> Result<Vec<RawRecord>, String> {
    if text.is_empty() {
        return Ok(Vec::new());
    }
    collect(needletail::parse_fastx_reader(text).map_err(|e| e.to_string())?)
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
}
