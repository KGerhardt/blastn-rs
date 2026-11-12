use super::tabular::Spec;
use super::*;

const FULL: &str = "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen qseq sseq btop score";

/// plus: query AC-GTA vs subject ACTG-T (a D, an I, a mismatch);
/// minus: query AAC-G vs subject AACTG on the minus strand.
fn rows() -> String {
    [
        "q1\ts1\t50.000\t6\t1\t2\t3\t7\t11\t15\t1.00e-05\t20.1\t20\t100\tAC-GTA\tACTG-T\t2-T1T-AT\t12",
        "q1\ts2\t80.000\t5\t0\t1\t11\t14\t105\t101\t0.002\t15.0\t20\t200\tAAC-G\tAACTG\t3-T1\t9",
    ]
    .join("\n")
        + "\n"
}

fn spec(s: &str) -> Format {
    Format::Tabular(Spec::parse(s).unwrap())
}

#[test]
fn btop_and_cigars_both_strands() {
    let (r, _) = read(&spec(FULL), &rows()).unwrap();
    assert_eq!(r[0].strand, Strand::Plus);
    assert_eq!(strings::cigar(&r[0], false).unwrap(), "2M1D1M1I1M");
    assert_eq!(strings::cigar(&r[0], true).unwrap(), "2=1D1=1I1X");
    assert_eq!(strings::btop(&r[0]).unwrap(), "2-T1T-AT");
    assert_eq!(r[1].strand, Strand::Minus);
    assert_eq!((r[1].qstart, r[1].qend, r[1].sstart, r[1].send), (10, 14, 100, 105));
    // subject-forward order: the reverse of the BTOP's
    assert_eq!(strings::cigar(&r[1], false).unwrap(), "1M1D3M");
    assert_eq!(strings::cigar(&r[1], true).unwrap(), "1=1D3=");
    assert_eq!(strings::btop(&r[1]).unwrap(), "3-T1");
    // the derived columns matched the given ones: nothing kept as extra
    assert!(r.iter().all(|x| x.extra.is_empty()), "{:?}", r[0].extra);

    // btop alone → cigar_eqx; cigar_eqx alone → btop needs letters
    let s = "6 qseqid sseqid qstart qend sstart send btop";
    let (b, _) = read(&spec(s), "q1\ts2\t11\t14\t105\t101\t3-T1\n").unwrap();
    assert_eq!(strings::cigar(&b[0], true).unwrap(), "1=1D3=");
    let (c, _) = read(&spec("6 qseqid sseqid qstart qend sstart send cigar_eqx"), "q1\ts2\t11\t14\t105\t101\t1=1D3=\n").unwrap();
    assert_eq!(c[0].columns().iter().map(|c| c.op).collect::<Vec<_>>(), b[0].columns().iter().map(|c| c.op).collect::<Vec<_>>());
    let e = strings::btop(&c[0]).unwrap_err();
    assert!(e.0.contains("residues at mismatches and gaps"), "{e}");
    // a mismatching btop next to qseq/sseq is refused
    let bad = rows().replace("2-T1T-AT", "2-T1T-AG");
    assert!(read(&spec(FULL), &bad).unwrap_err().0.contains("btop disagrees"));
}

fn round_trip(via: Format) {
    let t = spec(FULL);
    let (recs, _) = read(&t, &rows()).unwrap();
    let mid = write(&via, &recs).unwrap();
    assert!(losses(&via, &recs, &mid).unwrap().is_empty(), "{:?}\n{mid}", losses(&via, &recs, &mid));
    let (back, _) = read(&via, &mid).unwrap();
    assert_eq!(back, recs, "{mid}");
    assert_eq!(write(&t, &back).unwrap(), rows());
}

#[test]
fn tabular_paf_tabular() {
    round_trip(Format::Paf);
    let (recs, _) = read(&spec(FULL), &rows()).unwrap();
    let p = write(&Format::Paf, &recs).unwrap();
    let l: Vec<&str> = p.lines().collect();
    assert_eq!(
        l[1],
        "q1\t20\t10\t14\t-\ts2\t200\t100\t105\t4\t5\t255\tNM:i:1\tAS:i:9\tEV:f:0.002\tBS:f:15.0\tcg:Z:1=1D3=\tcs:Z:=C-a=GTT\tzb:Z:pident=80.000"
    );
}

#[test]
fn tabular_sam_tabular() {
    round_trip(Format::Sam);
    let (recs, _) = read(&spec(FULL), &rows()).unwrap();
    let s = write(&Format::Sam, &recs).unwrap();
    let l: Vec<&str> = s.lines().filter(|l| !l.starts_with('@')).collect();
    // plus: query 3-7 of 20 → 2H...13H; SEQ = the aligned query bases
    assert!(l[0].starts_with("q1\t0\ts1\t11\t255\t2H2=1D1=1I1X13H\t*\t0\t0\tACGTA\t*\tNM:i:3"), "{}", l[0]);
    assert!(l[0].contains("MD:Z:2^T1T0"), "{}", l[0]);
    // minus, second hit of q1: secondary; read orientation clips swap
    assert!(l[1].starts_with("q1\t272\ts2\t101\t255\t6H1=1D3=10H\t*\t0\t0\tCGTT\t*"), "{}", l[1]);
    assert!(s.contains("@SQ\tSN:s1\tLN:100\n@SQ\tSN:s2\tLN:200\n"));
}

#[test]
fn std_only_to_paf_and_back() {
    let s = spec("6 std qlen slen");
    let row = "q\ts\t98.765\t81\t1\t0\t1\t81\t1\t81\t1e-30\t100\t81\t500\n";
    let (r, _) = read(&s, row).unwrap();
    let p = write(&Format::Paf, &r).unwrap();
    assert!(p.starts_with("q\t81\t0\t81\t+\ts\t500\t0\t81\t80\t81\t255\t"), "{p}");
    assert!(losses(&Format::Paf, &r, &p).unwrap().is_empty());
    assert_eq!(write(&s, &read(&Format::Paf, &p).unwrap().0).unwrap(), row);
    // SAM needs a CIGAR
    assert!(write(&Format::Sam, &r).unwrap_err().0.contains("needs an alignment"));
}

#[test]
fn m_cigar_plus_sequences_gives_eqx() {
    let s = spec("6 qseqid sseqid qstart qend sstart send cigar");
    let query = Arc::new(b"GGACGTAGG".to_vec());
    let subject = b"TTACTGTTT".to_vec();
    // plus: query ACGTA (3-7) vs subject ACTGT (3-7): 2M1D1M1I1M
    let (mut r, _) = read(&s, "q\ts\t3\t7\t3\t7\t2M1D1M1I1M\n").unwrap();
    let e = strings::cigar(&r[0], true).unwrap_err();
    assert!(e.0.contains("--query-fasta") && e.0.contains("only an M CIGAR"), "{e}");
    r[0].add_query_sequence(query.clone()).unwrap();
    assert!(!r[0].has_eqx());
    r[0].add_subject_sequence(&subject).unwrap();
    assert_eq!(strings::cigar(&r[0], true).unwrap(), "2=1D1=1I1X");
    assert_eq!(strings::btop(&r[0]).unwrap(), "2-T1T-AT");
    assert_eq!(strings::aligned_strings(&r[0]).unwrap(), ("AC-GTA".into(), "ACTG-T".into()));
    // minus: query AACG (2-5) vs subject CAGTT (3-7) reverse-complemented
    let query = Arc::new(b"GAACGA".to_vec());
    let subject = b"GGCAGTTGG".to_vec();
    let (mut r, _) = read(&s, "q\ts\t2\t5\t7\t3\t1M1D3M\n").unwrap();
    r[0].add_query_sequence(query).unwrap();
    r[0].add_subject_sequence(&subject).unwrap();
    assert_eq!(strings::cigar(&r[0], true).unwrap(), "1=1D3=");
    assert_eq!(strings::btop(&r[0]).unwrap(), "3-T1");
    // a sequence that contradicts the alignment is refused
    let (mut r, _) = read(&spec(FULL), &rows()).unwrap();
    assert!(r[0].add_query_sequence(Arc::new(b"GGTTTTTGGGGGGGGGGGGG".to_vec())).is_err());
}

#[test]
fn missing_fields_are_named() {
    let s = spec("6 qseqid sseqid qstart qend sstart send btop");
    let (r, _) = read(&s, "q1\ts2\t11\t14\t105\t101\t3-T1\n").unwrap();
    assert!(write(&Format::Paf, &r).unwrap_err().0.contains("qlen"));
    assert!(write(&Format::Sam, &r).unwrap_err().0.contains("slen"));
    let e = write(&spec("6 qseqid qseq"), &r).unwrap_err();
    assert!(e.0.contains("qseq") && e.0.contains("every aligned query residue"), "{e}");
    assert!(write(&spec("6 qseqid evalue"), &r).unwrap_err().0.contains("evalue"));
    // no column list
    let none = Format::Tabular(Spec { columns: vec![], comments: false, delim: "\t".into() });
    assert!(read(&none, "a\tb\n").unwrap_err().0.contains("column list"));
    // missing coordinate columns are listed
    let e = read(&spec("6 qseqid sseqid qstart qend"), "a\tb\t1\t2\n").unwrap_err();
    assert!(e.0.contains("sstart, send"), "{e}");
    let e = read(&spec("6 qseqid sseqid"), "a\tb\tc\n").unwrap_err();
    assert!(e.0.contains("3 fields"), "{e}");
    assert!(Spec::parse("6 qseqid nosuch").unwrap_err().0.contains("nosuch"));
}

#[test]
fn outfmt7_fields_lines() {
    let t7 = spec(&FULL.replacen('6', "7", 1));
    let (recs, _) = read(&spec(FULL), &rows()).unwrap();
    let text = write(&t7, &recs).unwrap();
    assert!(text.starts_with("# Query: q1\n# Fields: query id, subject id, % identity, alignment length"));
    // read back with no spec at all: the # Fields line names the columns
    let bare = Format::Tabular(Spec { columns: vec![], comments: true, delim: "\t".into() });
    assert_eq!(read(&bare, &text).unwrap().0, recs);
}

#[test]
fn losses_are_reported() {
    let (recs, _) = read(&spec(FULL), &rows()).unwrap();
    let std = spec("6 std");
    let out = write(&std, &recs).unwrap();
    let l = losses(&std, &recs, &out).unwrap();
    let names: Vec<&str> = l.iter().map(|x| x.0.as_str()).collect();
    for want in ["query length", "subject length", "edit script", "score"] {
        assert!(names.contains(&want), "{names:?}");
    }
    // PAF extras that tabular cannot hold
    let p = write(&Format::Paf, &recs).unwrap().replace("\tcg:Z", "\ttp:A:P\tcg:Z");
    let (pr, _) = read(&Format::Paf, &p).unwrap();
    assert_eq!(pr[0].extra("tag:tp"), Some("A:P"));
    let out = write(&spec(FULL), &pr).unwrap();
    assert_eq!(losses(&spec(FULL), &pr, &out).unwrap(), vec![("tag tp".to_string(), 2)]);
    // ... but PAF → SAM keeps them
    let s = write(&Format::Sam, &pr).unwrap();
    assert!(losses(&Format::Sam, &pr, &s).unwrap().is_empty());
}

#[test]
fn sam_md_splits_m() {
    let sam = "@SQ\tSN:s\tLN:10\nr\t0\ts\t3\t255\t2S2M1D1M1I1M1S\t*\t0\t0\tGGACGTAG\t*\tMD:Z:2^T1T0\n";
    let (r, _) = read(&Format::Sam, sam).unwrap();
    assert_eq!(strings::cigar(&r[0], true).unwrap(), "2=1D1=1I1X");
    assert_eq!(strings::btop(&r[0]).unwrap(), "2-T1T-AT");
    assert_eq!(r[0].query.as_deref().map(|v| v.as_slice()), Some(&b"GGACGTAG"[..]));
    assert_eq!((r[0].qstart, r[0].qend, r[0].qlen), (2, 7, Some(8)));
    let back = write(&Format::Sam, &r).unwrap();
    assert!(back.contains("\t2S2=1D1=1I1X1S\t*\t0\t0\tGGACGTAG\t*\tNM:i:3\tMD:Z:2^T1T0\tzb:Z:pident=50.000\n"), "{back}");
    // cs-only PAF carries the difference letters
    let paf = "q\t5\t0\t5\t+\tt\t9\t1\t6\t3\t6\t60\tcs:Z::2-t:1+t*ta\n";
    let (p, _) = read(&Format::Paf, paf).unwrap();
    assert_eq!(strings::btop(&p[0]).unwrap(), "2-T1T-AT");
    assert_eq!(p[0].extra("mapq"), Some("60"));
    assert_eq!(write(&Format::Paf, &p).unwrap(), "q\t5\t0\t5\t+\tt\t9\t1\t6\t3\t6\t60\tNM:i:3\tcg:Z:2=1D1=1I1X\tcs:Z::2-t:1+t*ta\tzb:Z:pident=50.000\n");
}

#[test]
fn blast_sam_roles_swapped() {
    // stock -outfmt 17: the query is the reference; this read is the
    // subject, aligned on the minus strand.
    let sam = "@HD\tVN:1.2\n@SQ\tSN:Query_1\tLN:20\n@PG\tID:0\tPN:blastn\n\
               BL_ORD_ID:1\t16\tQuery_1\t11\t255\t95H3M1I1M100H\t*\t0\t0\t*\t*\tAS:i:9\tEV:f:0.002\tNM:i:1\tPI:f:100.00\n";
    assert!(read(&Format::Sam, sam).unwrap_err().0.contains("blast-sam"));
    let (r, _) = read(&Format::BlastSam, sam).unwrap();
    let r = &r[0];
    assert_eq!((r.qname.as_str(), r.sname.as_str()), ("Query_1", "BL_ORD_ID:1"));
    assert_eq!((r.qstart, r.qend, r.qlen), (10, 14, Some(20)));
    assert_eq!((r.sstart, r.send, r.slen), (100, 105, Some(200)));
    assert_eq!(strings::cigar(r, false).unwrap(), "1M1D3M");
    // BLAST's NM (gap columns) and PI (non-gap identity) under explicit names
    assert_eq!(r.extra, vec![("NM_B".to_string(), "1".to_string()), ("PI_B".to_string(), "100.00".to_string())]);
    let s = write(&Format::Sam, &[Alignment { slen: Some(200), ..r.clone() }]).unwrap();
    assert!(s.contains("\tzb:Z:NM_B=1;PI_B=100.00\n"), "{s}");
}

#[test]
fn zb_escapes() {
    let s = spec("6 qseqid sseqid qstart qend sstart send qlen slen btop stitle");
    let row = "q\ts\t1\t3\t1\t3\t3\t3\t3\ta;b=c%d e\n";
    let (r, _) = read(&s, row).unwrap();
    let p = write(&Format::Paf, &r).unwrap();
    assert!(p.contains(";stitle=a%3Bb%3Dc%25d e"), "{p}");
    assert_eq!(write(&s, &read(&Format::Paf, &p).unwrap().0).unwrap(), row);
}

#[test]
fn converter_columns() {
    let (recs, _) = read(&spec(FULL), &rows()).unwrap();
    let out = write(&spec("6 qseqid NM_S NM_B PI_B"), &recs).unwrap();
    assert_eq!(out, "q1\t3\t2\t75.00\nq1\t1\t1\t100.00\n");
    let t7 = write(&spec("7 qseqid NM_S"), &recs).unwrap();
    assert!(t7.contains("# Fields: query id, NM_S\n"), "{t7}");
    // NM_S needs =/X
    let (m, _) = read(&spec("6 qseqid sseqid qstart qend sstart send cigar"), "q\ts\t3\t7\t3\t7\t2M1D1M1I1M\n").unwrap();
    assert!(write(&spec("6 NM_S"), &m).unwrap_err().0.contains("NM_S"));
    assert_eq!(write(&spec("6 NM_B"), &m).unwrap(), "2\n");
}
