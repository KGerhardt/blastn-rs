//! Opens the search target: a database with its id, taxonomy and mask
//! filters applied, or the `-subject` sequences.

#![allow(unused_imports)]
use super::*;

/// Prefix of database errors, as in BLAST (exit status 2).
pub const DB_ERROR: &str = "BLAST Database error: ";


impl Target {
    pub fn open(r: &Resolved) -> Result<Self, String> {
        Ok(match &r.target {
            CliTarget::Db(name) => {
                let mut db = SeqDb::open_filtered(name).map_err(|e| format!("{DB_ERROR}{e}"))?;
                let ids = match &r.id_list {
                    Some(l) => Some(
                        crate::db::seqdb::IdFilter::read(&l.path, l.kind, l.negative, r.warts_and_all)
                            .map_err(|e| format!("{DB_ERROR}{e}"))?,
                    ),
                    None => None,
                };
                let tax = match &r.tax {
                    Some(t) => {
                        if db.volumes.iter().any(|v| v.version == 4) {
                            return Err(format!("{DB_ERROR}Taxonomy filtering is not supported in v4 BLAST dbs"));
                        }
                        let list: Vec<String> = match &t.ids {
                            crate::cli::frontend::TaxIds::Inline(v) => {
                                v.split(',').filter(|x| !x.is_empty()).map(String::from).collect()
                            }
                            crate::cli::frontend::TaxIds::File(p) => crate::db::filter::TaxFilter::read_list(p)?,
                        };
                        Some(crate::db::filter::TaxFilter::new(&list, t.negative, t.exact, r.warts_and_all)?)
                    }
                    None => None,
                };
                let mut user: Vec<&dyn crate::db::seqdb::DeflineFilter> = Vec::new();
                if let Some(f) = &ids {
                    user.push(f);
                }
                if let Some(f) = &tax {
                    user.push(f);
                }
                db.apply_filters(&user, r.warts_and_all).map_err(|e| format!("{DB_ERROR}{e}"))?;
                // As in BLAST's TaxIdsToOids, a positive taxonomy list that
                // matches nothing is an error. A negative one only warns.
                if tax.as_ref().is_some_and(|t| !t.taxids.is_empty() && !t.negative) && db.totals().num_seqs == 0 {
                    let base = name.rsplit('/').next().unwrap_or(name);
                    return Err(format!("{DB_ERROR}Taxonomy ID(s) not found in the {base} database."));
                }
                if let Some(m) = &r.db_mask {
                    db.masks = crate::db::mask::DbMasks::open(&db, m)?;
                }
                Target::Db(db)
            }
            CliTarget::Subject { path, range } => {
                // A subject without a definition line is one sequence, as in BLAST.
                let raw = crate::seq::fasta::read_file_bare(std::path::Path::new(path))?;
                if raw.is_empty() {
                    return Err(format!("{path}: the -subject file holds no sequences"));
                }
                let mut rep = subjects::ReadReport::default();
                let recs = subjects::ncbi_nucleotide(&raw, &mut rep)?;
                if r.parse_deflines {
                    for x in &recs {
                        let d = crate::db::seqid::reader_title(&x.defline);
                        let id = d.split(|&c| c <= 0x20).next().unwrap_or(&[]);
                        if !id.is_empty() {
                            crate::db::defline::parse_fasta_ids(&String::from_utf8_lossy(id))?;
                        }
                    }
                }
                Target::Subjects(subjects::build(&recs, range.map(|x| (x.from, x.to)), r.lcase_masking)?)
            }
        })
    }
}
