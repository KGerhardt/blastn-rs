//! Selections of sequences from a BLAST database, named the way
//! `blastdbcmd` names them: ids (`-entry` lists, `-entry_batch` lines with
//! per-line ranges and strands) or every sequence. A [`Fetcher`] resolves
//! ids with blastdbcmd 2.17's lookup rules and gives each selected
//! sequence's FASTA header and letters, the same bytes blastdbcmd prints.
//!
//! `blastdbcmd` prints through it, and the search engines take their
//! queries from it (`-query-db`), so a pipeline need not write sequences to
//! a file only to read them back.

mod lookup;

use std::io::{self, BufRead};

use crate::db::extract::{self, Header};
use crate::db::seqdb::SeqDb;
use crate::db::seqread::IupacReader;
use crate::db::sidecar::Sidecar;

pub use lookup::Index;

/// A sequence range: 0-based `from`, inclusive `to` (None: to the end).
/// `from` is None for NCBI's "-1", which selects the whole sequence.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Range {
    pub from: Option<u32>,
    pub to: Option<u32>,
}

/// `NStr::StringToInt` with its messages.
fn range_int(s: &str) -> Result<i64, String> {
    let digits = s.strip_prefix('+').unwrap_or(s);
    if digits.is_empty() || !digits.bytes().all(|c| c.is_ascii_digit()) {
        return Err(format!("Cannot convert string '{s}' to Int8"));
    }
    digits.parse::<i64>().ok().filter(|n| *n <= i32::MAX as i64).ok_or_else(|| format!("Cannot convert string '{s}' to int, overflow"))
}

/// `ParseSequenceRangeOpenEnd`: "from-to", 1-based, `to` optional.
pub fn parse_range(s: &str) -> Result<Range, String> {
    const E: &str = "Failed to parse sequence range";
    let tokens: Vec<&str> = s.split('-').collect();
    let (front, back) = (tokens[0], tokens[tokens.len() - 1]);
    if front.is_empty() {
        return Err(format!("{E} (start cannot be empty)"));
    }
    let from = range_int(front)?;
    let mut to = None;
    if !back.is_empty() {
        let t = range_int(back)?;
        if from <= 0 || t <= 0 {
            return Err(format!("{E} (range elements cannot be less than or equal to 0)"));
        }
        if from > t {
            return Err(format!("{E} (start cannot be larger than stop)"));
        }
        to = Some((t - 1) as u32);
    }
    Ok(Range { from: (from >= 1).then(|| (from - 1) as u32), to })
}

/// Which part of a sequence is taken, and on which strand.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct View {
    pub range: Option<Range>,
    pub minus: bool,
}

impl View {
    /// One `-entry_batch` line's specifiers (`x_ModifyConfigForBatchEntry`).
    /// Err holds a mask algorithm id, which none can be valid for.
    pub fn from_batch(spec: &str) -> Result<View, i64> {
        let mut c = View::default();
        for tok in spec.split([' ', '\t']).filter(|t| !t.is_empty()) {
            if tok.contains('-') {
                if let Ok(r) = parse_range(tok) {
                    c.range = Some(r);
                }
            } else if tok.eq_ignore_ascii_case("minus") {
                c.minus = true;
            } else if tok.bytes().all(|b| b.is_ascii_digit()) && tok.parse::<i32>().is_ok() {
                // the message names the first all-digit token, valid or not
                let first = spec.split([' ', '\t']).find(|t| !t.is_empty() && t.bytes().all(|b| b.is_ascii_digit()));
                return Err(first.and_then(|t| t.parse().ok()).unwrap_or(0));
            }
        }
        Ok(c)
    }
}

/// The 0-based inclusive span a range selects in a sequence of `len`, or
/// None for the whole sequence.
pub fn span(r: Option<Range>, len: usize) -> Option<(usize, usize)> {
    let r = r?;
    let from = r.from? as usize;
    let to = r.to.map_or(usize::MAX, |t| t as usize).min(len.wrapping_sub(1));
    (from <= to && len > 0).then_some((from, to))
}

/// One `-entry_batch` line: id, then specifiers. Blank lines give None.
/// A CR from a CRLF line is kept, as NCBI keeps it.
pub fn batch_line(line: &[u8]) -> Option<(String, String)> {
    let line = String::from_utf8_lossy(line);
    let t = line.trim_matches([' ', '\t']);
    if t.is_empty() {
        return None;
    }
    Some(match t.find([' ', '\t']) {
        Some(p) => (t[..p].to_string(), t[p..].trim_matches([' ', '\t']).to_string()),
        None => (t.to_string(), String::new()),
    })
}

/// Every line of an `-entry_batch` input.
pub fn batch_lines(input: impl BufRead) -> io::Result<Vec<(String, String)>> {
    let mut out = Vec::new();
    for line in input.split(b'\n') {
        out.extend(batch_line(&line?));
    }
    Ok(out)
}

/// One item of a selection, in order.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Pick {
    Seq { oid: usize, view: View },
    /// An `-entry` id with no sequence ("Entry not found").
    NotFound(String),
    /// An `-entry_batch` id with no sequence ("Skipped").
    Skipped(String),
    /// An `-entry_batch` line naming a mask algorithm.
    BadAlgorithm { id: String, algorithm: i64 },
}

/// Queries named in a database: blast-rs's `-query-db` with
/// `-query-entries` or `-query-batch`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct QuerySelection {
    pub db: String,
    /// Comma-separated ids, as `blastdbcmd -entry`.
    pub entries: Option<String>,
    /// A file of `blastdbcmd -entry_batch` lines; `-` is standard input.
    pub batch: Option<String>,
}

impl QuerySelection {
    /// The selected sequences as the FASTA `blastdbcmd` prints for them,
    /// which the engines read like a query file, and what blastdbcmd would
    /// report for ids it skips ("Entry not found: ID", "Skipped ID"). As
    /// in blastdbcmd, a `-query-entries` list where no id is found is an
    /// error.
    pub fn read(&self) -> Result<(Vec<u8>, Vec<String>), String> {
        use crate::{db::mask::OPTIONS_ERROR, engine::DB_ERROR};
        let db = SeqDb::open(self.db.trim()).map_err(|e| format!("{DB_ERROR}{e}"))?;
        let f = Fetcher::new(&db);
        let picks = match (&self.entries, &self.batch) {
            (Some(list), _) => f.entries(list, View::default()).map_err(|e| format!("{OPTIONS_ERROR}-query-entries: {e}"))?,
            (None, Some(path)) => {
                let lines = if path == "-" {
                    batch_lines(io::stdin().lock())
                } else {
                    std::fs::File::open(path).and_then(|h| batch_lines(io::BufReader::new(h)))
                }
                .map_err(|e| format!("{OPTIONS_ERROR}-query-batch {path}: {e}"))?;
                f.batch(&lines).map_err(|e| format!("{OPTIONS_ERROR}-query-batch: {e}"))?
            }
            (None, None) => return Err("-query-db needs -query-entries or -query-batch".into()),
        };
        let mut out = Vec::new();
        let mut skipped = Vec::new();
        let mut found = 0;
        for p in &picks {
            match p {
                Pick::Seq { oid, view } => {
                    found += 1;
                    f.write_fasta(*oid, *view, 80, &mut out)?
                }
                Pick::NotFound(id) => skipped.push(format!("Entry not found: {id}")),
                Pick::Skipped(id) => skipped.push(format!("Skipped {id}")),
                Pick::BadAlgorithm { id, algorithm } => {
                    skipped.push(format!("Invalid filtering algorithm ID: {algorithm}"));
                    skipped.push(format!("Skipped {id}"));
                }
            }
        }
        if found == 0 && self.entries.is_some() {
            return Err(format!("{OPTIONS_ERROR}-query-db {}: Entry or entries not found in BLAST database", self.db));
        }
        Ok((out, skipped))
    }

    /// [`Self::read`], reporting each skipped id on standard error.
    pub fn fasta(&self) -> Result<Vec<u8>, String> {
        let (text, skipped) = self.read()?;
        for m in skipped {
            eprintln!("Warning: [query-db] {m}");
        }
        Ok(text)
    }
}

const NO_V5: &str = "blast-rs does not look up ids in version 5 databases yet";

/// Resolves selections in one database and reads what they select.
pub struct Fetcher<'a> {
    pub db: &'a SeqDb,
    pub index: Index<'a>,
    starts: Vec<usize>,
    sidecars: Vec<Option<Sidecar>>,
    reader: IupacReader<'a>,
}

impl<'a> Fetcher<'a> {
    pub fn new(db: &'a SeqDb) -> Self {
        let mut starts = vec![0];
        for v in &db.volumes {
            starts.push(starts.last().unwrap() + v.num_oids as usize);
        }
        Fetcher { db, index: Index::new(db), starts, sidecars: Vec::new(), reader: IupacReader::new(db) }
    }

    /// Opens (building if needed) every volume's sidecar, for whole-database
    /// reads.
    pub fn load_sidecars(&mut self) -> Result<(), String> {
        self.sidecars = self.db.volumes.iter().map(|v| Sidecar::open_or_build(v).map(Some)).collect::<Result<_, _>>()?;
        Ok(())
    }

    fn check_ids(&self) -> Result<(), String> {
        match self.db.volumes.iter().any(|v| v.version == 5) {
            true => Err(NO_V5.into()),
            false => Ok(()),
        }
    }

    /// The OIDs one `-entry` id names (`x_GetOids`); empty when not found.
    pub fn entry_oids(&self, id: &str) -> Result<Vec<usize>, String> {
        self.check_ids()?;
        self.index.entry_oids(id)
    }

    /// A `-entry` list (comma-separated ids), each with `view`.
    pub fn entries(&self, list: &str, view: View) -> Result<Vec<Pick>, String> {
        let mut out = Vec::new();
        for id in list.split(',') {
            let oids = self.entry_oids(id)?;
            if oids.is_empty() {
                out.push(Pick::NotFound(id.to_string()));
            }
            out.extend(oids.into_iter().map(|oid| Pick::Seq { oid, view }));
        }
        Ok(out)
    }

    /// `-entry_batch` lines, every id looked up first
    /// (`x_ProcessBatchEntry_NoDup`).
    pub fn batch(&self, lines: &[(String, String)]) -> Result<Vec<Pick>, String> {
        self.check_ids()?;
        let oids = lines.iter().map(|(id, _)| self.index.batch_oid(id)).collect::<Result<Vec<_>, _>>()?;
        Ok(lines.iter().zip(oids).map(|((id, spec), oid)| match (oid, View::from_batch(spec)) {
            (None, _) => Pick::Skipped(id.clone()),
            (Some(_), Err(algorithm)) => Pick::BadAlgorithm { id: id.clone(), algorithm },
            (Some(oid), Ok(view)) => Pick::Seq { oid, view },
        }).collect())
    }

    /// Every sequence the database includes, in order.
    pub fn all(&self, view: View) -> Vec<Pick> {
        (0..self.db.num_oids()).filter(|&o| self.db.included(o)).map(|oid| Pick::Seq { oid, view }).collect()
    }

    fn sidecar_row(&self, oid: usize) -> Option<(&Sidecar, std::ops::Range<usize>, usize)> {
        let (v, local) = self.db.locate_index(oid);
        let s = self.sidecars.get(v)?.as_ref()?;
        Some((s, s.rows_of(local), self.starts[v]))
    }

    pub fn header(&self, oid: usize) -> Result<Header, String> {
        if let Some((s, rows, _)) = self.sidecar_row(oid)
            && let Some(h) = s.header(rows.start)
        {
            return Ok(h);
        }
        extract::header(&self.db.deflines(oid)?)
    }

    /// The `-outfmt` fields of each definition line of `oid`.
    pub fn fields(&self, oid: usize) -> Result<Vec<extract::Fields>, String> {
        if let Some((s, rows, base)) = self.sidecar_row(oid) {
            return Ok(rows.map(|r| s.fields(r, base)).collect());
        }
        Ok(self.db.deflines(oid)?.iter().map(extract::fields).collect())
    }

    /// Half-open positions `view` takes from `oid`, and the inclusive span
    /// when it is a proper range (None: the whole sequence).
    pub fn window(&self, oid: usize, view: View) -> (usize, usize, Option<(usize, usize)>) {
        let n = self.db.seq_len(oid);
        let sp = span(view.range, n);
        let (a, b) = sp.map_or((0, n), |(a, b)| (a, b + 1));
        (a, b, sp)
    }

    /// The FASTA header line blastdbcmd prints, without `>` or newline.
    pub fn title(&self, oid: usize, view: View) -> Result<Vec<u8>, String> {
        let h = self.header(oid)?;
        let (_, _, sp) = self.window(oid, view);
        let range = sp.map(|(a, b)| if view.minus { format!(":c{}-{}", b + 1, a + 1) } else { format!(":{}-{}", a + 1, b + 1) });
        let mut line = h.line(range.as_deref());
        line.remove(0); // '>'
        Ok(line)
    }

    /// Appends the letters `view` takes from `oid` to `out`.
    pub fn sequence(&self, oid: usize, view: View, out: &mut Vec<u8>) {
        let (a, b, _) = self.window(oid, view);
        self.reader.read(oid, a, b, view.minus, out);
    }

    /// Writes the record as blastdbcmd's FASTA, lines `width` long.
    pub fn write_fasta(&self, oid: usize, view: View, width: usize, out: &mut dyn io::Write) -> Result<(), String> {
        let mut line = vec![b'>'];
        line.extend(self.title(oid, view)?);
        line.push(b'\n');
        out.write_all(&line).map_err(|e| e.to_string())?;
        let (a, b, _) = self.window(oid, view);
        self.reader.write_lines(oid, a, b, view.minus, width, out).map_err(|e| e.to_string())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ranges() {
        let r = |s| parse_range(s);
        assert_eq!(r("5-20"), Ok(Range { from: Some(4), to: Some(19) }));
        assert_eq!(r("5"), Ok(Range { from: Some(4), to: Some(4) }));
        assert_eq!(r("5-10-20"), Ok(Range { from: Some(4), to: Some(19) }));
        assert_eq!(r("5-"), Ok(Range { from: Some(4), to: None }));
        assert_eq!(r("0-"), Ok(Range { from: None, to: None }));
        assert_eq!(r("+5-10"), Ok(Range { from: Some(4), to: Some(9) }));
        assert_eq!(r("-5").unwrap_err(), "Failed to parse sequence range (start cannot be empty)");
        assert_eq!(r("20-5").unwrap_err(), "Failed to parse sequence range (start cannot be larger than stop)");
        assert_eq!(r("0-5").unwrap_err(), "Failed to parse sequence range (range elements cannot be less than or equal to 0)");
        assert_eq!(r(" 5-10").unwrap_err(), "Cannot convert string ' 5' to Int8");
        assert_eq!(r("99999999999-1").unwrap_err(), "Cannot convert string '99999999999' to int, overflow");
        assert_eq!(span(Some(Range { from: Some(989), to: Some(4999) }), 1000), Some((989, 999)));
        assert_eq!(span(Some(Range { from: Some(1000), to: None }), 1000), None);
        assert_eq!(span(Some(Range { from: Some(999), to: None }), 1000), Some((999, 999)));
    }

    #[test]
    fn batch_specs() {
        assert_eq!(batch_line(b"  gi|5 \t10-20 MINUS\r"), Some(("gi|5".into(), "10-20 MINUS\r".into())));
        assert_eq!(batch_line(b" \t "), None);
        let v = View::from_batch("10-20 minus").unwrap();
        assert_eq!(v, View { range: Some(Range { from: Some(9), to: Some(19) }), minus: true });
        assert_eq!(View::from_batch("x-y plus"), Ok(View::default()));
        assert_eq!(View::from_batch("1-5 7"), Err(7));
        assert_eq!(View::from_batch("99999999999 7"), Err(99999999999));
    }
}
