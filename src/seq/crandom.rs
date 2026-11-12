//! NCBI's `CRandom` (`util/random_gen.{hpp,cpp}`), shared by every place
//! BLAST draws random bases: makeblastdb and `-subject` ambiguity
//! resolution (seeded with the length) and DUST's N conversion (default
//! state, `mask::dust`).

/// NCBI's `CRandom` (lagged Fibonacci, `util/random_gen`): `new(seed)` is
/// `SetSeed` (with its 330 warm-up draws), `default_state()` is `Reset()`.
#[derive(Clone)]
pub struct CRandom {
    state: [u32; 33],
    rj: usize,
    rk: usize,
}

impl CRandom {
    pub fn new(seed: u32) -> Self {
        let mut state = [0u32; 33];
        state[0] = seed;
        for i in 1..33 {
            state[i] = 1103515245u32.wrapping_mul(state[i - 1]).wrapping_add(12345);
        }
        let mut r = CRandom { state, rj: 12, rk: 32 };
        for _ in 0..10 * 33 {
            r.get();
        }
        r
    }

    /// `CRandom()`: the default (unseeded) generator, `Reset()`'s fixed
    /// state with no warm-up (`util/random_gen.cpp:234-264`).
    pub fn default_state() -> Self {
        const SM_STATE: [u32; 33] = [
            0xd53f1852, 0xdfc78b83, 0x4f256096, 0x0e643df7, 0x82c359bf, 0xc7794dfa, 0xd5e9ffaa, 0x2c8cb64a,
            0x2f07b334, 0xad5a7eb5, 0x96dc0cde, 0x6fc24589, 0xa5853646, 0xe71576e2, 0x0dae30df, 0xb09ce711,
            0x5e56ef87, 0x4b4b0082, 0x6f4f340e, 0xc5bb17e8, 0xd788d765, 0x67498087, 0x9d7aba26, 0x261351d4,
            0x411ee7ea, 0x0393a263, 0x2c5a5835, 0xc115fcd8, 0x25e9132c, 0xd0c6e906, 0xc2bc5b2d, 0x6c065c98,
            0x6e37bd55,
        ];
        CRandom { state: SM_STATE, rj: 12, rk: 32 }
    }

    pub fn get(&mut self) -> u32 {
        let r = self.state[self.rk].wrapping_add(self.state[self.rj]);
        self.state[self.rk] = r;
        if self.rk == 0 {
            self.rk = 32;
            self.rj = self.rj.wrapping_sub(1);
            if self.rj == usize::MAX {
                self.rj = 32;
            }
        } else {
            self.rk -= 1;
            if self.rj == 0 {
                self.rj = 32;
            } else {
                self.rj -= 1;
            }
        }
        r >> 1
    }
}
