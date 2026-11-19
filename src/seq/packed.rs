//! 2-bit packed bases as BLAST databases store them (4 per byte, the first
//! base in the high bits), and the padding contract of unpacked subjects.

/// Padding around each unpacked sequence, in bytes (readable on both sides:
/// the SIMD ungapped kernel and the gapped lanes read past the ends).
pub const PAD: usize = 64;

/// Base `pos` (0..=3) of a 2-bit packed sequence (4 bases per byte, first
/// base in the high bits).
#[inline]
pub fn base_at(packed: &[u8], pos: usize) -> u8 {
    (packed[pos / 4] >> (6 - 2 * (pos % 4))) & 3
}

/// Byte `b` of a packed sequence as its four bases (blastna 0..=3).
static LUT: [[u8; 4]; 256] = {
    let mut t = [[0u8; 4]; 256];
    let mut b = 0;
    while b < 256 {
        t[b] = [(b >> 6) as u8 & 3, (b >> 4) as u8 & 3, (b >> 2) as u8 & 3, b as u8 & 3];
        b += 1;
    }
    t
};

/// Bases `pos..pos + 8` of a packed sequence as eight bytes, base `pos` in
/// the low byte: `u64::from_le_bytes` over the same bases unpacked.
/// Needs `pos + 8 <= 4 * p.len()`.
#[inline(always)]
pub fn bytes8(p: &[u8], pos: usize) -> u64 {
    let b = pos >> 2;
    // 16 bases from byte b; the 8 wanted start at base pos & 3 of them
    let w = match p.get(b..b + 4) {
        Some(x) => u32::from_be_bytes(x.try_into().unwrap()),
        None => (0..4).fold(0u32, |w, k| w << 8 | *p.get(b + k).unwrap_or(&0) as u32),
    };
    let v = (w << (2 * (pos & 3))) >> 16;
    u32::from_le_bytes(LUT[(v >> 8) as usize]) as u64 | (u32::from_le_bytes(LUT[(v & 0xff) as usize]) as u64) << 32
}

/// Appends bases `from..to` of a packed sequence to `out` (blastna 0..=3;
/// whole bytes through a 256-entry table).
pub fn unpack_into(p: &[u8], from: usize, to: usize, out: &mut Vec<u8>) {
    let mut k = from;
    while k < to && k & 3 != 0 {
        out.push(base_at(p, k));
        k += 1;
    }
    let full = to & !3;
    if k < full {
        out.reserve(full - k);
        for &b in &p[k / 4..full / 4] {
            out.extend_from_slice(&LUT[b as usize]);
        }
        k = full;
    }
    while k < to {
        out.push(base_at(p, k));
        k += 1;
    }
}

/// Paint `code` over `[a, b)` on `runs` (sorted, disjoint): what overlaps
/// is trimmed or split, so later paints win, as writing them in order into
/// a decoded buffer would.
pub fn paint(runs: &mut Vec<(u32, u32, u8)>, a: u32, b: u32, code: u8) {
    if a >= b {
        return;
    }
    let i = runs.partition_point(|r| r.1 <= a);
    let mut j = i;
    while j < runs.len() && runs[j].0 < b {
        j += 1;
    }
    // at most three pieces: no heap allocation per call
    let mut put = [(0u32, 0u32, 0u8); 3];
    let mut n = 0;
    if i < j && runs[i].0 < a {
        put[n] = (runs[i].0, a, runs[i].2);
        n += 1;
    }
    put[n] = (a, b, code);
    n += 1;
    if i < j && runs[j - 1].1 > b {
        put[n] = (b, runs[j - 1].1, runs[j - 1].2);
        n += 1;
    }
    if i == runs.len() {
        runs.extend_from_slice(&put[..n]); // the usual case: runs come in order
    } else {
        runs.splice(i..j, put[..n].iter().copied());
    }
}

/// One subject as the traceback and the ungapped re-evaluation read it:
/// the decoded subject between sentinels (`sb`: index `x` is position
/// `x - 1`, `sb[0]` and `sb[len + 1]` are 15), but held only as windows,
/// sorted and disjoint, each one contiguous buffer. Every read of one HSP
/// lies inside one window (decode_ranges.md §2.2), which
/// [`Subj::win_at`] selects by any sb index the HSP reads.
#[derive(Clone, Copy, Debug)]
pub struct Subj<'a> {
    /// the subject's length
    pub s_len: i32,
    /// per window: (first sb index, start in `buf`); a window ends where
    /// the next one starts in `buf`
    wins: &'a [(i32, u32)],
    buf: &'a [u8],
}

/// One window of a [`Subj`]: sb index `x` is `buf[x - lo]`.
#[derive(Clone, Copy, Debug)]
pub struct SubjView<'a> {
    pub buf: &'a [u8],
    pub lo: i32,
}

impl<'a> Subj<'a> {
    /// The whole decoded subject `sb` (between sentinels) as one window.
    pub fn whole(sb: &'a [u8]) -> Self {
        Subj { s_len: sb.len() as i32 - 2, wins: &[(0, 0)], buf: sb }
    }

    /// The index of the window holding sb index `x` (the last one starting
    /// at or before it; the first when none does).
    #[inline]
    pub fn win_at(&self, x: i32) -> usize {
        self.wins.partition_point(|w| w.0 <= x).saturating_sub(1)
    }

    #[inline]
    pub fn win(&self, k: usize) -> SubjView<'a> {
        let (lo, at) = self.wins[k];
        let end = self.wins.get(k + 1).map_or(self.buf.len(), |w| w.1 as usize);
        SubjView { buf: &self.buf[at as usize..end], lo }
    }

    pub fn n_wins(&self) -> usize {
        self.wins.len()
    }

    /// [`Self::win`] of [`Self::win_at`].
    #[inline]
    pub fn view(&self, x: i32) -> SubjView<'a> {
        self.win(self.win_at(x))
    }
}

impl SubjView<'_> {
    /// sb index `x` (bounds-checked: a read outside the window panics).
    #[inline]
    pub fn sb(&self, x: i32) -> u8 {
        self.buf[(x - self.lo) as usize]
    }

    /// Whether sb indices `x0..x1` all lie in the window.
    #[inline]
    pub fn covers(&self, x0: i32, x1: i32) -> bool {
        self.lo <= x0 && x1 <= self.lo + self.buf.len() as i32
    }
}

/// Reusable storage for the decoded windows of a group's subjects (one
/// per worker): [`SubjArena::clear`], one [`SubjArena::push`] per subject
/// (windows appended through [`SubjArena::window`]), then
/// [`SubjArena::subj`].
#[derive(Default, Debug)]
pub struct SubjArena {
    pub buf: Vec<u8>,
    wins: Vec<(i32, u32)>,
    /// per subject: (length, first window, first byte); the bytes of a
    /// group's subjects can pass 4 GiB (long queries' windows on a 2 Gb
    /// genome), so the byte offset is a usize
    subj: Vec<(i32, u32, usize)>,
    /// scratch for the window list (the override runs are shared per
    /// subject: `Target::runs_shared`)
    pub ranges: Vec<(usize, usize)>,
}

impl SubjArena {
    pub fn clear(&mut self) {
        self.buf.clear();
        self.wins.clear();
        self.subj.clear();
    }

    /// Starts a subject of length `s_len`; its windows follow.
    pub fn push(&mut self, s_len: usize) {
        self.subj.push((s_len as i32, self.wins.len() as u32, self.buf.len()));
    }

    /// Starts a window of the current subject at sb index `lo`; its bytes
    /// are appended to `buf` next.
    pub fn window(&mut self, lo: usize) {
        let b0 = self.subj.last().unwrap().2;
        self.wins.push((lo as i32, (self.buf.len() - b0) as u32));
    }

    /// Subject `i` (in push order).
    pub fn subj(&self, i: usize) -> Subj<'_> {
        let (s_len, w0, b0) = self.subj[i];
        let (w1, b1) = self.subj.get(i + 1).map_or((self.wins.len(), self.buf.len()), |s| (s.1 as usize, s.2));
        Subj { s_len, wins: &self.wins[w0 as usize..w1], buf: &self.buf[b0..b1] }
    }
}

/// Merges sorted-or-not subject ranges `[a, b)` (clamped to `0..len`) into
/// sorted disjoint sb windows: each range `[a, b)` becomes sb `[a, b + 2)`
/// (positions `a - 1 ..= b`, sentinels included at the ends), and windows
/// closer than `gap` merge.
pub fn sb_windows(ranges: &mut [(usize, usize)], len: usize, gap: usize, out: &mut Vec<(usize, usize)>) {
    out.clear();
    ranges.sort_unstable();
    for &(a, b) in ranges.iter() {
        let (a, b) = (a.min(len), (b.min(len) + 2).max(a.min(len)));
        match out.last_mut() {
            Some(m) if a <= m.1 + gap => m.1 = m.1.max(b),
            _ => out.push((a, b)),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn unpack_into_matches_base_at() {
        let p: Vec<u8> = (0..64u32).map(|i| (i.wrapping_mul(2654435761) >> 7) as u8).collect();
        for from in 0..20 {
            for to in from..(from + 40).min(256) {
                let mut v = Vec::new();
                unpack_into(&p, from, to, &mut v);
                let want: Vec<u8> = (from..to).map(|k| base_at(&p, k)).collect();
                assert_eq!(v, want, "{from}..{to}");
            }
        }
    }

    #[test]
    fn paint_matches_a_painted_buffer() {
        let mut x = 0x9e37_79b9_7f4a_7c15u64;
        let mut rnd = |n: u64| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x % n.max(1)
        };
        for _ in 0..300 {
            let len = 1 + rnd(400) as usize;
            let mut buf = vec![0u8; len];
            let mut runs = Vec::new();
            for _ in 0..rnd(12) {
                let a = rnd(len as u64 + 5) as u32;
                let b = (a + 1 + rnd(40) as u32).min(len as u32);
                let c = 4 + rnd(11) as u8;
                paint(&mut runs, a.min(len as u32), b, c);
                for v in buf.iter_mut().take(b as usize).skip(a as usize) {
                    *v = c;
                }
            }
            let mut got = vec![0u8; len];
            for &(a, b, c) in &runs {
                got[a as usize..b as usize].fill(c);
            }
            assert!(runs.windows(2).all(|w| w[0].1 <= w[1].0));
            assert_eq!(got, buf);
        }
    }
}
