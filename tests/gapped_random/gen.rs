// Random lane tasks for gapped_random.rs (include!; in a subdirectory so
// Cargo does not build it as a test of its own).

pub struct Rng(pub u64);
impl Rng {
    pub fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    pub fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
    pub fn range(&mut self, lo: i64, hi: i64) -> i64 {
        lo + self.below((hi - lo + 1) as u64) as i64
    }
}

pub fn matrix(rng: &mut Rng) -> [[i32; 16]; 16] {
    let mut m = [[0i32; 16]; 16];
    for (i, row) in m.iter_mut().enumerate() {
        for (j, v) in row.iter_mut().enumerate() {
            *v = if i == 15 || j == 15 {
                SENTINEL_SCORE
            } else if i < 4 && j < 4 {
                if i == j { rng.range(3, 12) as i32 } else { rng.range(-20, 2) as i32 }
            } else if rng.below(4) == 0 {
                -32768
            } else {
                rng.range(-6, 1) as i32
            };
        }
    }
    m
}

/// One round of random lane tasks: parameters, query, subject, tasks (the
/// tasks point into the returned query and subject).
pub fn gen_round(rng: &mut Rng, round: usize)
                 -> (GappedParams, Box<Query>, Box<Vec<u8>>, Vec<DpTask>, Box<Vec<u8>>, Vec<DpTask<PackedSrc>>) {
    let m = matrix(rng);
    let gap_open = rng.range(0, 30) as i32;
    let gap_extend = rng.range(1, 8) as i32;
    let xdrop = if round % 25 == 0 { rng.range(1000, 5000) } else { rng.range(1, 300) } as i32;
    let gp = GappedParams::new(&m, gap_open, gap_extend, xdrop, 0, 0);
    let s_len = rng.range(12, 3000) as usize;
    let sb: Box<Vec<u8>> = Box::new((0..s_len).map(|_| rng.below(4) as u8).collect());
    let mut seqs = Vec::new();
    for _ in 0..rng.range(1, 3) {
        let (a, b) = (rng.below(s_len as u64) as usize, rng.below(s_len as u64) as usize);
        let (a, b) = (a.min(b), a.max(b) + 1);
        let div = rng.range(0, 30) as u64;
        let mut q = Vec::new();
        for &c in &sb[a..b] {
            match rng.below(100) {
                r if r < div / 3 => {}
                r if r < 2 * div / 3 => q.extend([c, rng.below(4) as u8]),
                r if r < div => q.push(rng.below(4) as u8),
                _ if rng.below(200) == 0 => q.push(rng.range(4, 14) as u8),
                _ => q.push(c),
            }
        }
        while q.len() < 12 {
            q.push(rng.below(4) as u8);
        }
        seqs.push(q);
    }
    seqs.push((0..rng.range(12, 500)).map(|_| rng.below(4) as u8).collect());
    let q = Box::new(Query::from_seqs(&seqs));
    // the subject 2-bit packed too: the same tasks read from it
    let mut packed: Box<Vec<u8>> = Box::new(vec![0u8; s_len.div_ceil(4)]);
    for (k, &c) in sb.iter().enumerate() {
        packed[k / 4] |= c << (6 - 2 * (k % 4));
    }
    let mut tasks = Vec::new();
    let mut ptasks = Vec::new();
    for _ in 0..rng.range(1, 60) {
        let c = rng.below(q.contexts.len() as u64) as usize;
        let (cs, cl) = (q.contexts[c].start, q.contexts[c].len as i32);
        let hi_q = cl as i64 - 9 + 3;
        let hi_s = s_len as i64 - 9 + 3;
        let (q_off, s_off) = (rng.range(0, hi_q) as i32, rng.range(0, hi_s) as i32);
        let ug = rng.range(1, 400) as i32;
        let (l, r, _, _) = DpTask::pair(&gp, &q, cs, cl, &sb, q_off, s_off, ug);
        tasks.push(l);
        tasks.extend(r);
        let (l, r, _, _) = DpTask::pair_packed(&gp, &q, cs, cl, &packed, s_len, q_off, s_off, ug);
        ptasks.push(l);
        ptasks.extend(r);
    }
    (gp, q, sb, tasks, packed, ptasks)
}
