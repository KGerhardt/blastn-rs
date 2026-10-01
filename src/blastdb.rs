//! Reader for single-volume BLAST nucleotide databases (`.nin` + `.nsq`,
//! format version 4 or 5).
//!
//! Exact mode must seed from the database's 2-bit sequence, not the FASTA:
//! makeblastdb stores ambiguous bases as substitute bases in `.nsq` (with
//! the true codes kept separately), and BLAST scans that 2-bit data. The
//! traceback stage sees the true codes (`blastna`).

use std::{fs, io, path::Path};

pub struct NuclDb {
    /// the whole `.nsq` file
    nsq: Vec<u8>,
    /// byte offset of each sequence's packed data in `nsq`
    seq_off: Vec<u32>,
    /// end of each sequence's packed data, including the final byte that
    /// holds the base count (BLAST's extenders may read it)
    seq_end: Vec<u32>,
    /// length in bases of each sequence
    len: Vec<u32>,
    /// every sequence unpacked to one 2-bit code per byte, each preceded by
    /// `PAD` bytes and the last followed by `PAD` more, so fixed-width block
    /// loads around any sequence stay in bounds
    bases: Vec<u8>,
    /// index in `bases` of each sequence's first base
    bases_at: Vec<usize>,
    /// byte range of each sequence's ambiguity data in `nsq`
    amb_off: Vec<u32>,
    amb_end: Vec<u32>,
    /// the whole `.nhr` file and each sequence's header range in it
    nhr: Vec<u8>,
    hdr: Vec<u32>,
}

/// ncbi4na code to blastna (SeqDB_ncbina8_to_blastna8)
const NCBI4NA_TO_BLASTNA: [u8; 16] = [15, 0, 1, 6, 2, 4, 9, 13, 3, 8, 5, 12, 7, 11, 10, 14];

/// Padding around each unpacked sequence, in bytes.
pub const PAD: usize = 64;

fn bad(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

struct Cursor<'a> {
    b: &'a [u8],
    at: usize,
}

impl Cursor<'_> {
    fn take(&mut self, n: usize) -> io::Result<&[u8]> {
        let s = self.b.get(self.at..self.at + n).ok_or_else(|| bad(".nin truncated"))?;
        self.at += n;
        Ok(s)
    }
    fn be32(&mut self) -> io::Result<u32> {
        Ok(u32::from_be_bytes(self.take(4)?.try_into().unwrap()))
    }
    fn le64(&mut self) -> io::Result<u64> {
        Ok(u64::from_le_bytes(self.take(8)?.try_into().unwrap()))
    }
    fn string(&mut self) -> io::Result<()> {
        let n = self.be32()? as usize;
        self.take(n).map(|_| ())
    }
    fn be32s(&mut self, n: usize) -> io::Result<Vec<u32>> {
        (0..n).map(|_| self.be32()).collect()
    }
}

impl NuclDb {
    /// Open `<prefix>.nin` / `<prefix>.nsq`.
    pub fn open(prefix: impl AsRef<Path>) -> io::Result<Self> {
        let p = prefix.as_ref().as_os_str().to_owned();
        let with = |ext: &str| {
            let mut s = p.clone();
            s.push(ext);
            s
        };
        let nin = fs::read(with(".nin"))?;
        let nsq = fs::read(with(".nsq"))?;
        let nhr = fs::read(with(".nhr"))?;
        let mut c = Cursor { b: &nin, at: 0 };
        let version = c.be32()?;
        if version != 4 && version != 5 {
            return Err(bad(format!("unsupported BLAST db version {version}")));
        }
        if c.be32()? != 0 {
            return Err(bad("not a nucleotide database"));
        }
        if version == 5 {
            c.be32()?; // volume number
        }
        c.string()?; // title
        if version == 5 {
            c.string()?; // LMDB file name
        }
        c.string()?; // date
        let n = c.be32()? as usize;
        let _total = c.le64()?;
        let _max_len = c.be32()?;
        let hdr = c.be32s(n + 1)?;
        let seq = c.be32s(n + 1)?;
        let amb = c.be32s(n + 1)?;

        // Packed data runs from seq[i] to amb[i]; the last byte's low two
        // bits hold the number of bases in it (0-3).
        let mut len = Vec::with_capacity(n);
        for i in 0..n {
            let (a, b) = (seq[i] as usize, amb[i] as usize);
            if b <= a || b > nsq.len() {
                return Err(bad(format!("bad offsets for oid {i}")));
            }
            len.push(((b - a - 1) * 4 + (nsq[b - 1] & 3) as usize) as u32);
        }
        let total: usize = len.iter().map(|&l| l as usize + PAD).sum::<usize>() + PAD;
        let (mut bases, mut bases_at) = (Vec::with_capacity(total), Vec::with_capacity(n));
        for i in 0..n {
            bases.resize(bases.len() + PAD, 0);
            bases_at.push(bases.len());
            let packed = &nsq[seq[i] as usize..amb[i] as usize];
            bases.extend((0..len[i] as usize).map(|p| base_at(packed, p)));
        }
        bases.resize(bases.len() + PAD, 0);
        for i in 0..n {
            if amb[i] > seq[i + 1] || seq[i + 1] as usize > nsq.len() {
                return Err(bad(format!("bad ambiguity offsets for oid {i}")));
            }
        }
        Ok(NuclDb { nsq, seq_off: seq[..n].to_vec(), seq_end: amb[..n].to_vec(), len, bases, bases_at,
                    amb_off: amb[..n].to_vec(), amb_end: seq[1..=n].to_vec(), nhr, hdr })
    }

    #[inline]
    pub fn num_seqs(&self) -> usize {
        self.len.len()
    }

    #[inline]
    pub fn len(&self, oid: usize) -> usize {
        self.len[oid] as usize
    }

    /// The sequence packed four bases per byte, first base in the high bits
    /// (BLAST's ncbi2na, as `subject->sequence` sees it), through the final
    /// byte, whose low two bits hold the number of bases in it.
    #[inline]
    pub fn packed(&self, oid: usize) -> &[u8] {
        &self.nsq[self.seq_off[oid] as usize..self.seq_end[oid] as usize]
    }

    /// The sequence unpacked, one 2-bit code per byte.
    #[inline]
    pub fn bases(&self, oid: usize) -> &[u8] {
        &self.bases[self.bases_at[oid]..self.bases_at[oid] + self.len(oid)]
    }

    /// The whole unpacked buffer and the index of `oid`'s first base in it;
    /// `PAD` bytes before and after every sequence are readable.
    #[inline]
    pub fn bases_padded(&self, oid: usize) -> (&[u8], usize) {
        (&self.bases, self.bases_at[oid])
    }

    /// The sequence as BLAST's traceback reads it (`GetAmbigSeq` in
    /// blastna with sentinels): the 2-bit bases (which are their own blastna
    /// codes) with the ambiguity runs put back, framed by a sentinel (15) at
    /// index 0 and index len + 1; base k is at k + 1.
    pub fn blastna(&self, oid: usize) -> Vec<u8> {
        let mut v = Vec::with_capacity(self.len(oid) + 2);
        v.push(15);
        v.extend_from_slice(self.bases(oid));
        v.push(15);
        for (pos, len, code) in self.ambiguities(oid) {
            let (a, b) = ((pos as usize).min(self.len(oid)), (pos as usize + len as usize).min(self.len(oid)));
            v[a + 1..b + 1].fill(NCBI4NA_TO_BLASTNA[code as usize]);
        }
        v
    }

    /// The ambiguity runs of a sequence, as (position, length, ncbi4na
    /// code), decoded as SeqDB does (`s_SeqDBRebuildDNA_NA8`): big-endian
    /// words, the first a count whose top bit marks the long format (two
    /// words per run).
    pub fn ambiguities(&self, oid: usize) -> Vec<(u32, u32, u8)> {
        let raw = &self.nsq[self.amb_off[oid] as usize..self.amb_end[oid] as usize];
        let w: Vec<u32> = raw.chunks_exact(4).map(|c| u32::from_be_bytes(c.try_into().unwrap())).collect();
        let mut out = Vec::new();
        let Some(&first) = w.first() else { return out };
        let long = first & 0x8000_0000 != 0;
        let num = (first & 0x7FFF_FFFF) as usize;
        let mut i = 1;
        while i < num + 1 && i < w.len() {
            let code = ((w[i] >> 28) & 0xF) as u8;
            let (len, pos) = if long {
                (((w[i] >> 16) & 0xFFF) + 1, *w.get(i + 1).unwrap_or(&0))
            } else {
                (((w[i] >> 24) & 0xF) + 1, w[i] & 0xFF_FFFF)
            };
            out.push((pos, len, code));
            i += if long { 2 } else { 1 };
        }
        out
    }

    /// The sequence's title, as makeblastdb stored it in its
    /// `Blast-def-line` (BER in `.nhr`), for a database built without
    /// `-parse_seqids` (Seq-id `gnl|BL_ORD_ID|n`, the only kind BLAST then
    /// replaces by the title's first token). Err for any other layout.
    pub fn title(&self, oid: usize) -> io::Result<&[u8]> {
        let rec = &self.nhr[self.hdr[oid] as usize..self.hdr[oid + 1] as usize];
        let head = [0x30, 0x80, 0x30, 0x80, 0xa0, 0x80, 0x1a];
        if !rec.starts_with(&head) {
            return Err(bad(format!("oid {oid}: unexpected header layout")));
        }
        let mut at = head.len();
        let first = *rec.get(at).ok_or_else(|| bad("header truncated"))?;
        at += 1;
        let len = if first < 0x80 {
            first as usize
        } else {
            let nb = (first & 0x7f) as usize;
            let mut l = 0usize;
            for _ in 0..nb {
                l = (l << 8) | *rec.get(at).ok_or_else(|| bad("header truncated"))? as usize;
                at += 1;
            }
            l
        };
        let title = rec.get(at..at + len).ok_or_else(|| bad("header truncated"))?;
        let rest = &rec[at + len..];
        let id_head = [0x00, 0x00, 0xa1, 0x80, 0x30, 0x80, 0xaa, 0x80, 0x30, 0x80, 0xa0, 0x80, 0x1a, 0x09];
        if !(rest.starts_with(&id_head) && rest[id_head.len()..].starts_with(b"BL_ORD_ID")) {
            return Err(bad(format!("oid {oid}: Seq-id is not gnl|BL_ORD_ID (built with -parse_seqids?)")));
        }
        Ok(title)
    }

    /// 2-bit code (A0 C1 G2 T3) of base `pos`.
    #[inline]
    pub fn base(&self, oid: usize, pos: usize) -> u8 {
        base_at(self.packed(oid), pos)
    }
}

#[inline]
pub fn base_at(packed: &[u8], pos: usize) -> u8 {
    (packed[pos / 4] >> (6 - 2 * (pos % 4))) & 3
}
