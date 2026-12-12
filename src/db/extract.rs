//! What blastdbcmd prints for a sequence's definition lines, as BLAST
//! 2.17's `CBlastDBExtractor` and `CBlastDeflineUtil::ProcessFastaDeflines`
//! compute it: the `-outfmt` fields `%g %i %a %t %T` per defline, and the
//! FASTA header line (`%f`, the default output).

use crate::db::defline::{Defline, ObjectId, SeqId, worst_rank};

/// The `-outfmt` fields of one defline.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Fields {
    /// `%g`: the first GI, or None for `N/A`.
    pub gi: Option<i64>,
    /// `%i`: `AsFastaString` of the best id (`WorstRank`).
    pub seqid: String,
    /// `%a`: `GetBareId` of the same id.
    pub accession: String,
    /// `%t`: the stored title, None when it is not set (`N/A`).
    pub title: Option<Vec<u8>>,
    /// `%T`.
    pub taxid: i64,
    /// The best id is `gnl|BL_ORD_ID|n`, whose n is the database-wide OID
    /// (SeqDB rewrites it), so `seqid` and `accession` depend on where the
    /// volume sits in the database.
    pub bl_ord: bool,
}

pub fn fields(d: &Defline) -> Fields {
    let best = worst_rank(&d.seqids);
    let gi = d.seqids.iter().find_map(|x| match x {
        SeqId::Gi(g) => Some(*g),
        _ => None,
    });
    Fields {
        gi,
        seqid: best.map(SeqId::fasta).unwrap_or_default(),
        accession: best.map(SeqId::bare_id).unwrap_or_default(),
        title: d.title.clone(),
        taxid: d.taxid.unwrap_or(0),
        bl_ord: matches!(best, Some(SeqId::General { db, .. }) if db == "BL_ORD_ID"),
    }
}

/// `%i` and `%a` for a `gnl|BL_ORD_ID` id at database-wide OID `oid`.
pub fn bl_ord_fields(oid: usize) -> (String, String) {
    (format!("gnl|BL_ORD_ID|{oid}"), format!("BL_ORD_ID:{oid}"))
}

/// A sequence's FASTA header, split where blastdbcmd puts a range.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Header {
    /// The text after `>` and before the range (or the space). None for a
    /// database without parsed ids (`gnl|BL_ORD_ID`), whose header is the
    /// range, then the title, with no space between.
    pub id: Option<String>,
    pub title: Vec<u8>,
}

impl Header {
    /// The header line without the newline. `range` is `:from-to` or
    /// `:cto-from` (1-based) when blastdbcmd prints a range.
    pub fn line(&self, range: Option<&str>) -> Vec<u8> {
        let mut out = vec![b'>'];
        match &self.id {
            None => {
                if let Some(r) = range {
                    out.extend_from_slice(r.as_bytes());
                    out.push(b' ');
                }
            }
            Some(id) => {
                out.extend_from_slice(id.as_bytes());
                if let Some(r) = range {
                    out.extend_from_slice(r.as_bytes());
                }
                out.push(b' ');
            }
        }
        out.extend_from_slice(&self.title);
        out
    }
}

/// The FASTA header of a sequence with these deflines
/// (`ProcessFastaDeflines` without -ctrl_a). Refused: several deflines and
/// titles containing " >", whose rewriting needs NCBI's full Seq-id parser.
pub fn header(set: &[Defline]) -> Result<Header, String> {
    let [d] = set else {
        return Err(format!("FASTA output of sequences with {} definition lines is not supported yet", set.len()));
    };
    let title = d.title.clone().unwrap_or_default();
    let Some(first) = d.seqids.first() else {
        return Err("a definition line has no sequence id".into());
    };
    match first {
        SeqId::General { db, .. } if db == "BL_ORD_ID" => Ok(Header { id: None, title }),
        SeqId::Local(o) => {
            let id = match o {
                ObjectId::Id(v) => v.to_string(),
                ObjectId::Str(s) => s.clone(),
            };
            Ok(Header { id: Some(id), title })
        }
        _ => {
            // s_ConfigureDeflineTitle rewrites ids after " >"
            if title.windows(2).any(|w| w == b" >") {
                return Err("FASTA output of titles containing \" >\" is not supported yet".into());
            }
            let best = worst_rank(&d.seqids).expect("an id");
            Ok(Header { id: Some(best.bare_id()), title })
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn d(ids: Vec<SeqId>, title: Option<&str>) -> Defline {
        Defline { title: title.map(|t| t.as_bytes().to_vec()), seqids: ids, ..Default::default() }
    }

    #[test]
    fn headers() {
        let gi = d(vec![SeqId::Gi(1)], Some(""));
        assert_eq!(header(std::slice::from_ref(&gi)).unwrap().line(None), b">gi|1 ");
        assert_eq!(header(&[gi]).unwrap().line(Some(":2-5")), b">gi|1:2-5 ");
        let s = d(vec![SeqId::Gi(1)], Some("gi|5:1001-1100"));
        assert_eq!(header(&[s]).unwrap().line(Some(":c20-5")), b">gi|1:c20-5 gi|5:1001-1100");
        let l = d(vec![SeqId::Local(ObjectId::Str("chr2".into()))], None);
        assert_eq!(header(&[l]).unwrap().line(None), b">chr2 ");
        let o = d(vec![SeqId::General { db: "BL_ORD_ID".into(), tag: ObjectId::Id(0) }], Some("gi|1 seq1"));
        assert_eq!(header(std::slice::from_ref(&o)).unwrap().line(None), b">gi|1 seq1");
        assert_eq!(header(&[o]).unwrap().line(Some(":2-5")), b">:2-5 gi|1 seq1");
        let f = fields(&d(vec![SeqId::General { db: "BL_ORD_ID".into(), tag: ObjectId::Id(3) }], Some("t")));
        assert!(f.bl_ord && f.gi.is_none());
        assert!(header(&[d(vec![SeqId::Gi(1)], Some("a >gi|2 b"))]).is_err());
    }
}
