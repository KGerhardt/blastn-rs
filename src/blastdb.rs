//! Reader for single-volume BLAST nucleotide databases (`.nin` + `.nsq`,
//! format version 4 or 5).
//!
//! Exact mode must seed from the database's 2-bit sequence, not the FASTA:
//! makeblastdb stores ambiguous bases as substitute bases in `.nsq` (with
//! the true codes kept separately), and BLAST scans that 2-bit data.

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
}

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
        let _hdr = c.be32s(n + 1)?;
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
        Ok(NuclDb { nsq, seq_off: seq[..n].to_vec(), seq_end: amb[..n].to_vec(), len, bases, bases_at })
    }

    pub fn num_seqs(&self) -> usize {
        self.len.len()
    }

    pub fn len(&self, oid: usize) -> usize {
        self.len[oid] as usize
    }

    /// The sequence packed four bases per byte, first base in the high bits
    /// (BLAST's ncbi2na, as `subject->sequence` sees it), through the final
    /// byte, whose low two bits hold the number of bases in it.
    pub fn packed(&self, oid: usize) -> &[u8] {
        &self.nsq[self.seq_off[oid] as usize..self.seq_end[oid] as usize]
    }

    /// The sequence unpacked, one 2-bit code per byte.
    pub fn bases(&self, oid: usize) -> &[u8] {
        &self.bases[self.bases_at[oid]..self.bases_at[oid] + self.len(oid)]
    }

    /// The whole unpacked buffer and the index of `oid`'s first base in it;
    /// `PAD` bytes before and after every sequence are readable.
    pub fn bases_padded(&self, oid: usize) -> (&[u8], usize) {
        (&self.bases, self.bases_at[oid])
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
