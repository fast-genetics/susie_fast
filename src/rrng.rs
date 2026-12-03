// SPDX-License-Identifier: GPL-3.0-or-later
// Part of susie_fast (https://github.com/fast-genetics/susie_fast). See LICENSE and THIRD_PARTY.md.
//! R's default RNG (Mersenne-Twister, set.seed scrambling) and sample() with "Rejection" sampling,
//! so that susieR's purity subsample of 100 variants is the same draw as in R. The generator is
//! fast_core's (`fast_rlib::rng`).
pub struct RRng(fast_rlib::rng::Rng);

impl RRng {
    /// R: set.seed(seed)
    pub fn set_seed(seed: u32) -> Self { RRng(fast_rlib::rng::Rng::set_seed(seed as i32)) }
    /// R's .Random.seed for the default generator: kind code, position, 624 state words.
    pub const R_KIND_DEFAULT: i32 = 10403;
    pub fn from_r_state(state: &[i32]) -> Result<Self, String> {
        if state.len() != 626 || state[0] != Self::R_KIND_DEFAULT {
            return Err("only R's default RNG (Mersenne-Twister, Inversion, Rejection) is supported".into());
        }
        fast_rlib::rng::Rng::from_random_seed(state).map(RRng)
    }
    pub fn to_r_state(&self) -> Vec<i32> { self.0.random_seed() }
    /// R: sample.int(n, k) without replacement, 0-based result (k <= n).
    pub fn sample_int(&mut self, n: usize, k: usize) -> Vec<usize> {
        self.0.sample_int(n as f64, k, false).expect("a sample no larger than the population").iter().map(|&v| v as usize - 1).collect()
    }
}
