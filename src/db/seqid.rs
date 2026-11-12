//! Sequence ids and titles as BLAST's readers and formatters see them:
//! the FASTA reader's title, `-parse_deflines`'s split, the seqid list,
//! accessions, gi, and `CDeflineGenerator`'s title cleanup.

use crate::db::defline::{Defline, SeqId, worst_rank};

pub fn c_isspace(c: u8) -> bool {
    matches!(c, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

/// The title the FASTA reader keeps (`CFastaDeflineReader::ParseDefline`,
/// without id parsing): leading white space skipped, cut at the first
/// control byte.
pub fn reader_title(d: &[u8]) -> &[u8] {
    let start = d.iter().position(|&c| !c_isspace(c)).unwrap_or(d.len());
    let r = &d[start..];
    &r[..r.iter().position(|&c| c < 0x20).unwrap_or(r.len())]
}

pub fn first_token(t: &[u8]) -> &[u8] {
    t.split(|&c| c == b' ').next().unwrap_or(&[])
}

/// `-parse_deflines`'s split of a defline (`CFastaDeflineReader`): the id
/// is the leading run of bytes above the space, the title the rest after
/// white space, cut at the first control byte.
pub fn split_defline(d: &[u8]) -> (&[u8], &[u8]) {
    let start = d.iter().position(|&c| !c_isspace(c)).unwrap_or(d.len());
    let r = &d[start..];
    let id_end = r.iter().position(|&c| c <= 0x20).unwrap_or(r.len());
    let (id, rest) = r.split_at(id_end);
    (id, reader_title(rest))
}

/// `CShowBlastDefline::GetSeqIdListString(ids, show_gi = true)`.
pub fn seqid_list(ids: &[SeqId]) -> String {
    let mut s = String::new();
    let gi = ids.iter().find(|i| matches!(i, SeqId::Gi(_)));
    if let Some(g) = gi {
        s += &g.fasta();
    }
    if let Some(best) = worst_rank(ids).filter(|b| !matches!(b, SeqId::Gi(_))) {
        if gi.is_some() {
            s.push('|');
        }
        s += &match best {
            SeqId::Local(_) => best.label_content(false),
            _ => best.fasta(),
        };
    }
    s
}

pub fn find_gi(ids: &[SeqId]) -> i64 {
    ids.iter().find_map(|i| if let SeqId::Gi(n) = i { Some(*n) } else { None }).unwrap_or(0)
}

pub fn acc(ids: &[SeqId], ver: bool) -> String {
    worst_rank(ids).map(|b| b.label_content(ver)).unwrap_or_default()
}

/// `CDeflineGenerator`'s cleanup as far as the first token needs it:
/// trailing `.,;~ `, the TPA-style prefixes, leading spaces, HTML entities.
pub fn clean_title(t: &[u8]) -> Vec<u8> {
    let s = String::from_utf8_lossy(t).into_owned();
    let mut s = s.trim_end_matches(['.', ',', ';', '~', ' ']).to_string();
    let lower = s.to_ascii_lowercase();
    for p in ["mag ", "mag:", "multispecies:", "tls:", "tpa:", "tsa:"] {
        if lower.starts_with(p) {
            s = s[p.len()..].to_string();
            break;
        }
    }
    for p in ["tpa_", "unverified_"] {
        if lower.starts_with(p) {
            if let Some(k) = s.find(':') {
                s = s[k + 1..].to_string();
            }
            break;
        }
    }
    let s = s.trim_start_matches(' ');
    let s = s.replace("&amp;", "&").replace("&lt;", "<").replace("&gt;", ">").replace("&quot;", "\"");
    s.trim_end_matches([',', ';', '~', ' ']).as_bytes().to_vec()
}

pub fn titles(dls: &[Defline]) -> (String, String) {
    let t = |d: &Defline| match d.title.as_ref().filter(|t| !t.is_empty()) {
        Some(t) => String::from_utf8_lossy(t).into_owned(),
        None => "N/A".into(),
    };
    let first = dls.first().map_or("N/A".into(), t);
    (first, dls.iter().map(t).collect::<Vec<_>>().join("<>"))
}
