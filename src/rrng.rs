// SPDX-License-Identifier: GPL-3.0-or-later
// Part of susie_fast (https://github.com/fast-genetics/susie_fast). See LICENSE and THIRD_PARTY.md.
//! R's default RNG (Mersenne-Twister, set.seed scrambling) and sample() with "Rejection" sampling,
//! so that susieR's purity subsample of 100 variants is the same draw as in R.
const N: usize = 624;
const M: usize = 397;
pub struct RRng { mt: [u32; N], mti: usize }

impl RRng {
    /// R: set.seed(seed)
    pub fn set_seed(seed: u32) -> Self {
        let mut s = seed;
        for _ in 0..50 { s = s.wrapping_mul(69069).wrapping_add(1); }
        let mut mt = [0u32; N];
        // i_seed[0] is the position slot (overwritten with 624 by FixupSeeds); the rest is mt[].
        s = s.wrapping_mul(69069).wrapping_add(1);
        for v in mt.iter_mut() { s = s.wrapping_mul(69069).wrapping_add(1); *v = s; }
        RRng { mt, mti: N }
    }
    /// R's .Random.seed for the default generator: kind code, position, 624 state words.
    pub const R_KIND_DEFAULT: i32 = 10403;
    pub fn from_r_state(state: &[i32]) -> Result<Self, String> {
        if state.len() != 626 || state[0] != Self::R_KIND_DEFAULT {
            return Err("only R's default RNG (Mersenne-Twister, Inversion, Rejection) is supported".into());
        }
        let mut mt = [0u32; N];
        for (m, &s) in mt.iter_mut().zip(&state[2..]) { *m = s as u32; }
        Ok(RRng { mt, mti: state[1] as usize })
    }
    pub fn to_r_state(&self) -> Vec<i32> {
        let mut out = vec![Self::R_KIND_DEFAULT, self.mti as i32];
        out.extend(self.mt.iter().map(|&m| m as i32));
        out
    }
    fn genrand(&mut self) -> f64 {
        const UPPER: u32 = 0x8000_0000; const LOWER: u32 = 0x7fff_ffff; const A: u32 = 0x9908_b0df;
        if self.mti >= N {
            let mt = &mut self.mt;
            for kk in 0..N - M {
                let y = (mt[kk] & UPPER) | (mt[kk + 1] & LOWER);
                mt[kk] = mt[kk + M] ^ (y >> 1) ^ if y & 1 == 1 { A } else { 0 };
            }
            for kk in N - M..N - 1 {
                let y = (mt[kk] & UPPER) | (mt[kk + 1] & LOWER);
                mt[kk] = mt[kk + M - N] ^ (y >> 1) ^ if y & 1 == 1 { A } else { 0 };
            }
            let y = (mt[N - 1] & UPPER) | (mt[0] & LOWER);
            mt[N - 1] = mt[M - 1] ^ (y >> 1) ^ if y & 1 == 1 { A } else { 0 };
            self.mti = 0;
        }
        let mut y = self.mt[self.mti];
        self.mti += 1;
        y ^= y >> 11;
        y ^= (y << 7) & 0x9d2c_5680;
        y ^= (y << 15) & 0xefc6_0000;
        y ^= y >> 18;
        y as f64 * 2.3283064365386963e-10
    }
    pub fn unif_rand(&mut self) -> f64 {
        const I2_32M1: f64 = 2.328306437080797e-10;
        let v = self.genrand();
        if v <= 0.0 { 0.5 * I2_32M1 } else if 1.0 - v <= 0.0 { 1.0 - 0.5 * I2_32M1 } else { v }
    }
    fn rbits(&mut self, bits: i32) -> f64 {
        let mut v: i64 = 0;
        let mut n = 0;
        while n <= bits {
            let v1 = (self.unif_rand() * 65536.0).floor() as i64;
            v = v.wrapping_mul(65536).wrapping_add(v1);
            n += 16;
        }
        if bits < 64 { v &= (1i64 << bits) - 1; }
        v as f64
    }
    fn unif_index(&mut self, dn: f64) -> usize {
        if dn <= 0.0 { return 0; }
        let bits = dn.log2().ceil() as i32;
        loop { let dv = self.rbits(bits); if dn > dv { return dv as usize; } }
    }
    /// R: sample.int(n, k) without replacement, 0-based result.
    pub fn sample_int(&mut self, n: usize, k: usize) -> Vec<usize> {
        let mut x: Vec<usize> = (0..n).collect();
        let mut n = n;
        let mut out = Vec::with_capacity(k);
        for _ in 0..k {
            let j = self.unif_index(n as f64);
            out.push(x[j]);
            n -= 1;
            x[j] = x[n];
        }
        out
    }
}
