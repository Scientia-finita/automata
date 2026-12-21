// Copyright 2026 Zuhal Karadavut
// SPDX-License-Identifier: Apache-2.0

//! Bit-packed 2D reversible Margolus block lattice-gas engine (`HppGas` and `Critters`).

use serde::{Deserialize, Serialize};

use super::MargolusRule;
use crate::elementary::splitmix64_next;

const EVEN_BITS: u64 = 0x5555_5555_5555_5555;

/// Bit-packed 2D reversible Margolus block lattice gas on an even-sized periodic torus.
///
/// Each horizontal row `y` (`0 <= y < height`) is packed into `words_per_row = width.div_ceil(64)`
/// `u64` words. A full step applies the 2x2 block rule on the even Margolus partition `(2i, 2j)`
/// followed by the odd partition `(2i + 1, 2j + 1)` wrapping periodically across the torus.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct HppGas {
    width: usize,
    height: usize,
    words_per_row: usize,
    rule: MargolusRule,
    words: Vec<u64>,
}

impl HppGas {
    /// Creates an empty (`0` particles) `width x height` periodic torus governed by `HppGas`.
    ///
    /// # Panics
    ///
    /// Panics if `width < 4`, `height < 4`, `width % 2 != 0`, or `height % 2 != 0`.
    pub fn new(width: usize, height: usize) -> Self {
        Self::with_rule(width, height, MargolusRule::HppGas)
    }

    /// Creates an empty (`0` particles) `width x height` periodic torus governed by `rule`.
    ///
    /// # Panics
    ///
    /// Panics if `width < 4`, `height < 4`, `width % 2 != 0`, or `height % 2 != 0`.
    pub fn with_rule(width: usize, height: usize, rule: MargolusRule) -> Self {
        assert!(
            width >= 4 && width.is_multiple_of(2),
            "HppGas width ({width}) must be an even integer >= 4"
        );
        assert!(
            height >= 4 && height.is_multiple_of(2),
            "HppGas height ({height}) must be an even integer >= 4"
        );
        let words_per_row = width.div_ceil(64);
        Self {
            width,
            height,
            words_per_row,
            rule,
            words: vec![0u64; height * words_per_row],
        }
    }

    /// Initializes a compressed gas confined to the left chamber (`x < width / 2`) at ~50%
    /// site occupancy while the right chamber (`x >= width / 2`) is pure vacuum (`0` particles).
    ///
    /// # Panics
    ///
    /// Panics if `width < 4`, `height < 4`, or either dimension is odd.
    pub fn chamber_expansion(width: usize, height: usize, seed: u64) -> Self {
        let mut gas = Self::new(width, height);
        let mut rng = seed;
        let chamber_width = width / 2;
        for y in 0..height {
            let mut bits = splitmix64_next(&mut rng);
            for x in 0..chamber_width {
                if x.is_multiple_of(64) && x > 0 {
                    bits = splitmix64_next(&mut rng);
                }
                if ((bits >> (x % 64)) & 1) != 0 {
                    gas.set(x, y, true);
                }
            }
        }
        gas
    }

    /// Initializes a high-density vertical slab (`[3 * width / 8, 5 * width / 8)`) in vacuum
    /// to launch symmetric left- and right-propagating macroscopic density waves.
    ///
    /// # Panics
    ///
    /// Panics if `width < 8`, `height < 4`, or either dimension is odd.
    pub fn density_wave_slab(width: usize, height: usize, seed: u64) -> Self {
        assert!(width >= 8, "density_wave_slab requires width >= 8");
        let mut gas = Self::new(width, height);
        let mut rng = seed;
        let x_start = (3 * width) / 8;
        let x_end = (5 * width) / 8;
        for y in 0..height {
            let bits_a = splitmix64_next(&mut rng);
            let bits_b = splitmix64_next(&mut rng);
            let dense_bits = bits_a | bits_b;
            for x in x_start..x_end {
                if ((dense_bits >> (x % 64)) & 1) != 0 {
                    gas.set(x, y, true);
                }
            }
        }
        gas
    }

    /// Constructs a `4 x 4` periodic torus directly from a 16-bit microstate integer.
    pub fn from_u16_torus4x4(state: u16, rule: MargolusRule) -> Self {
        let mut gas = Self::with_rule(4, 4, rule);
        for (y, slot) in gas.words.iter_mut().enumerate().take(4) {
            *slot = u64::from((state >> (y * 4)) & 0xF);
        }
        gas
    }

    /// Packs a `4 x 4` periodic torus into its canonical 16-bit microstate integer.
    ///
    /// # Panics
    ///
    /// Panics if `(self.width, self.height) != (4, 4)`.
    pub fn to_u16_torus4x4(&self) -> u16 {
        assert!(
            self.width == 4 && self.height == 4,
            "to_u16_torus4x4 requires a 4x4 torus"
        );
        let mut acc = 0u16;
        for (y, &word) in self.words.iter().enumerate().take(4) {
            let nibble = u16::try_from(word & 0xF).expect("4-bit nibble fits in u16");
            acc |= nibble << (y * 4);
        }
        acc
    }

    /// Returns lattice width.
    #[inline]
    pub fn width(&self) -> usize {
        self.width
    }

    /// Returns lattice height.
    #[inline]
    pub fn height(&self) -> usize {
        self.height
    }

    /// Returns active Margolus block rule.
    #[inline]
    pub fn rule(&self) -> MargolusRule {
        self.rule
    }

    /// Reads site occupancy at `(x, y)`.
    ///
    /// # Panics
    ///
    /// Panics if `x >= width` or `y >= height`.
    #[inline]
    pub fn get(&self, x: usize, y: usize) -> bool {
        assert!(
            x < self.width && y < self.height,
            "coordinates out of bounds"
        );
        let word = self.words[y * self.words_per_row + (x / 64)];
        ((word >> (x % 64)) & 1) != 0
    }

    /// Sets site occupancy at `(x, y)`.
    ///
    /// # Panics
    ///
    /// Panics if `x >= width` or `y >= height`.
    #[inline]
    pub fn set(&mut self, x: usize, y: usize, occupied: bool) {
        assert!(
            x < self.width && y < self.height,
            "coordinates out of bounds"
        );
        let idx = y * self.words_per_row + (x / 64);
        let mask = 1u64 << (x % 64);
        if occupied {
            self.words[idx] |= mask;
        } else {
            self.words[idx] &= !mask;
        }
    }

    /// Toggles site occupancy at `(x, y)` via single-bit XOR.
    ///
    /// # Panics
    ///
    /// Panics if `x >= width` or `y >= height`.
    #[inline]
    pub fn flip(&mut self, x: usize, y: usize) {
        assert!(
            x < self.width && y < self.height,
            "coordinates out of bounds"
        );
        let idx = y * self.words_per_row + (x / 64);
        self.words[idx] ^= 1u64 << (x % 64);
    }

    /// Counts exact total particle number across the entire torus.
    #[inline]
    pub fn total_particles(&self) -> usize {
        self.words
            .iter()
            .copied()
            .map(|w| w.count_ones() as usize)
            .sum()
    }

    /// Counts particles inside rectangular region `[x_start, x_end) x [y_start, y_end)`.
    ///
    /// # Panics
    ///
    /// Panics if bounds exceed `(width, height)` or `start > end`.
    pub fn region_particles(
        &self,
        x_range: std::ops::Range<usize>,
        y_range: std::ops::Range<usize>,
    ) -> usize {
        assert!(
            x_range.start <= x_range.end && x_range.end <= self.width,
            "invalid x_range"
        );
        assert!(
            y_range.start <= y_range.end && y_range.end <= self.height,
            "invalid y_range"
        );
        let mut count = 0usize;
        for y in y_range {
            for x in x_range.clone() {
                count += usize::from(self.get(x, y));
            }
        }
        count
    }

    /// Computes exact particle count in each vertical column `x in 0..width`.
    pub fn column_particle_counts(&self) -> Vec<usize> {
        let mut cols = vec![0usize; self.width];
        for y in 0..self.height {
            let row = &self.words[y * self.words_per_row..(y + 1) * self.words_per_row];
            for (word_idx, &word_val) in row.iter().enumerate() {
                let mut w = word_val;
                while w != 0 {
                    let bit = w.trailing_zeros() as usize;
                    cols[word_idx * 64 + bit] += 1;
                    w &= w - 1;
                }
            }
        }
        cols
    }

    /// Partitions the torus into `(width / block_w) * (height / block_h)` disjoint macrocells
    /// and returns the exact integer particle count inside each macrocell.
    ///
    /// # Panics
    ///
    /// Panics if `block_w == 0`, `block_h == 0`, `width % block_w != 0`, or `height % block_h != 0`.
    pub fn macrocell_particle_counts(&self, block_w: usize, block_h: usize) -> Vec<usize> {
        assert!(
            block_w > 0
                && block_h > 0
                && self.width.is_multiple_of(block_w)
                && self.height.is_multiple_of(block_h),
            "grid ({}, {}) must be divisible by macrocell ({block_w}, {block_h})",
            self.width,
            self.height
        );
        let macro_cols = self.width / block_w;
        let macro_rows = self.height / block_h;
        let mut counts = vec![0usize; macro_cols * macro_rows];

        if block_w == 8 && self.width.is_multiple_of(64) {
            for y in 0..self.height {
                let my = y / block_h;
                let row = &self.words[y * self.words_per_row..(y + 1) * self.words_per_row];
                for (word_idx, &word) in row.iter().enumerate() {
                    let bytes = word.to_le_bytes();
                    for (byte_idx, byte_val) in bytes.into_iter().enumerate() {
                        let mx = word_idx * 8 + byte_idx;
                        counts[my * macro_cols + mx] += byte_val.count_ones() as usize;
                    }
                }
            }
            return counts;
        }

        for y in 0..self.height {
            let my = y / block_h;
            let row = &self.words[y * self.words_per_row..(y + 1) * self.words_per_row];
            for (word_idx, &word_val) in row.iter().enumerate() {
                let mut w = word_val;
                while w != 0 {
                    let bit = w.trailing_zeros() as usize;
                    let x = word_idx * 64 + bit;
                    counts[my * macro_cols + (x / block_w)] += 1;
                    w &= w - 1;
                }
            }
        }
        counts
    }

    /// Computes exact bit-level Hamming distance against `other`.
    ///
    /// # Panics
    ///
    /// Panics if dimensions do not match.
    pub fn hamming_distance(&self, other: &Self) -> usize {
        assert!(
            self.width == other.width && self.height == other.height,
            "HppGas dimension mismatch"
        );
        self.words
            .iter()
            .zip(&other.words)
            .map(|(&lhs, &rhs)| (lhs ^ rhs).count_ones() as usize)
            .sum()
    }

    /// Advances one full Margolus cycle forward (even 2x2 partition followed by odd 2x2 partition).
    pub fn step_forward(&mut self) {
        self.apply_even_partition(false);
        self.apply_odd_partition(false);
    }

    /// Reverses one full Margolus cycle backward (inverse odd partition followed by inverse even).
    pub fn step_backward(&mut self) {
        self.apply_odd_partition(true);
        self.apply_even_partition(true);
    }

    /// Advances `steps` full Margolus cycles forward.
    pub fn evolve_forward(&mut self, steps: usize) {
        for _ in 0..steps {
            self.step_forward();
        }
    }

    /// Reverses `steps` full Margolus cycles backward.
    pub fn evolve_backward(&mut self, steps: usize) {
        for _ in 0..steps {
            self.step_backward();
        }
    }

    #[inline]
    fn row_tail_mask(&self) -> u64 {
        let rem = self.width % 64;
        if rem == 0 {
            u64::MAX
        } else {
            (1u64 << rem) - 1
        }
    }

    fn apply_even_partition(&mut self, inverse: bool) {
        let wpr = self.words_per_row;
        let tail_mask = self.row_tail_mask();
        let rule = self.rule;

        for pair_idx in 0..(self.height / 2) {
            let start = (2 * pair_idx) * wpr;
            let (top_row, rest) = self.words[start..].split_at_mut(wpr);
            let bot_row = &mut rest[..wpr];
            eval_swar_row_pair(rule, false, inverse, top_row, bot_row, tail_mask);
        }
    }

    fn apply_odd_partition(&mut self, inverse: bool) {
        let wpr = self.words_per_row;
        let tail_mask = self.row_tail_mask();
        let rule = self.rule;
        let width = self.width;

        for row_idx in 0..self.height {
            let row = &mut self.words[row_idx * wpr..(row_idx + 1) * wpr];
            shift_row_right_circular_1(row, width, tail_mask);
        }

        let odd_pairs = (self.height / 2) - 1;
        for pair_idx in 0..odd_pairs {
            let start = (2 * pair_idx + 1) * wpr;
            let (top_row, rest) = self.words[start..].split_at_mut(wpr);
            let bot_row = &mut rest[..wpr];
            eval_swar_row_pair(rule, true, inverse, top_row, bot_row, tail_mask);
        }

        let (first_rows, tail_rows) = self.words.split_at_mut((self.height - 1) * wpr);
        let row0 = &mut first_rows[..wpr];
        let row_last = &mut tail_rows[..wpr];
        eval_swar_row_pair(rule, true, inverse, row_last, row0, tail_mask);

        for row_idx in 0..self.height {
            let row = &mut self.words[row_idx * wpr..(row_idx + 1) * wpr];
            shift_row_left_circular_1(row, width, tail_mask);
        }
    }

    /// Scalar lookup-table reference step used to cross-verify the 64-bit SWAR block engine.
    pub fn step_scalar_reference(&mut self, inverse: bool) {
        if inverse {
            let odd_lut = self.rule.partition_lut(true, true);
            let even_lut = self.rule.partition_lut(false, true);
            self.apply_partition_scalar(1, &odd_lut);
            self.apply_partition_scalar(0, &even_lut);
        } else {
            let even_lut = self.rule.partition_lut(false, false);
            let odd_lut = self.rule.partition_lut(true, false);
            self.apply_partition_scalar(0, &even_lut);
            self.apply_partition_scalar(1, &odd_lut);
        }
    }

    fn apply_partition_scalar(&mut self, offset: usize, lut: &[u8; 16]) {
        for by in 0..(self.height / 2) {
            let y0 = (2 * by + offset) % self.height;
            let y1 = (y0 + 1) % self.height;
            for bx in 0..(self.width / 2) {
                let x0 = (2 * bx + offset) % self.width;
                let x1 = (x0 + 1) % self.width;
                let state = usize::from(self.get(x0, y0))
                    | (usize::from(self.get(x1, y0)) << 1)
                    | (usize::from(self.get(x0, y1)) << 2)
                    | (usize::from(self.get(x1, y1)) << 3);
                let next = lut[state];
                self.set(x0, y0, (next & 1) != 0);
                self.set(x1, y0, ((next >> 1) & 1) != 0);
                self.set(x0, y1, ((next >> 2) & 1) != 0);
                self.set(x1, y1, ((next >> 3) & 1) != 0);
            }
        }
    }
}

#[inline]
fn eval_swar_row_pair(
    rule: MargolusRule,
    odd_partition: bool,
    inverse: bool,
    top_row: &mut [u64],
    bot_row: &mut [u64],
    tail_mask: u64,
) {
    let last_idx = top_row.len() - 1;
    let use_ccw = odd_partition ^ inverse;
    for (idx, (top, bot)) in top_row.iter_mut().zip(bot_row.iter_mut()).enumerate() {
        let top_left = *top & EVEN_BITS;
        let top_right = (*top >> 1) & EVEN_BITS;
        let bot_left = *bot & EVEN_BITS;
        let bot_right = (*bot >> 1) & EVEN_BITS;

        let (next_top_left, next_top_right, next_bot_left, next_bot_right) = match rule {
            MargolusRule::HppGas => {
                let collision = !(top_left ^ bot_right)
                    & !(top_right ^ bot_left)
                    & (top_left ^ top_right)
                    & EVEN_BITS;
                let free = !collision & EVEN_BITS;
                if use_ccw {
                    (
                        (top_right & free) | (top_left & collision),
                        (bot_right & free) | (top_right & collision),
                        (top_left & free) | (bot_left & collision),
                        (bot_left & free) | (bot_right & collision),
                    )
                } else {
                    (
                        (bot_left & free) | (top_left & collision),
                        (top_left & free) | (top_right & collision),
                        (bot_right & free) | (bot_left & collision),
                        (top_right & free) | (bot_right & collision),
                    )
                }
            }
            MargolusRule::Critters => {
                let xor_all = top_left ^ top_right ^ bot_left ^ bot_right;
                let all_zero = !(top_left | top_right | bot_left | bot_right) & EVEN_BITS;
                let all_one = top_left & top_right & bot_left & bot_right;
                let at_least_two = (top_left & top_right)
                    | (bot_left & bot_right)
                    | ((top_left | top_right) & (bot_left | bot_right));
                let is_two = (!xor_all & EVEN_BITS) & !all_zero & !all_one;
                let is_three = xor_all & at_least_two;
                let is_one = xor_all & !at_least_two;

                let rot_mask = if inverse { is_one } else { is_three };
                let comp_mask = if inverse {
                    all_zero | all_one | is_three
                } else {
                    all_zero | all_one | is_one
                };

                let inv_top_left = !top_left & EVEN_BITS;
                let inv_top_right = !top_right & EVEN_BITS;
                let inv_bot_left = !bot_left & EVEN_BITS;
                let inv_bot_right = !bot_right & EVEN_BITS;

                (
                    (top_left & is_two) | (inv_top_left & comp_mask) | (inv_bot_right & rot_mask),
                    (top_right & is_two) | (inv_top_right & comp_mask) | (inv_bot_left & rot_mask),
                    (bot_left & is_two) | (inv_bot_left & comp_mask) | (inv_top_right & rot_mask),
                    (bot_right & is_two) | (inv_bot_right & comp_mask) | (inv_top_left & rot_mask),
                )
            }
        };

        let mut new_top = next_top_left | (next_top_right << 1);
        let mut new_bot = next_bot_left | (next_bot_right << 1);
        if idx == last_idx {
            new_top &= tail_mask;
            new_bot &= tail_mask;
        }
        *top = new_top;
        *bot = new_bot;
    }
}

#[inline]
fn shift_row_right_circular_1(row: &mut [u64], width: usize, tail_mask: u64) {
    let rem = width % 64;
    let top_bit = if rem == 0 { 63 } else { rem - 1 };
    let last = row.len() - 1;
    let wrap_bit = row[0] & 1;

    for idx in 0..last {
        row[idx] = (row[idx] >> 1) | ((row[idx + 1] & 1) << 63);
    }
    row[last] = ((row[last] >> 1) | (wrap_bit << top_bit)) & tail_mask;
}

#[inline]
fn shift_row_left_circular_1(row: &mut [u64], width: usize, tail_mask: u64) {
    let rem = width % 64;
    let top_bit = if rem == 0 { 63 } else { rem - 1 };
    let last = row.len() - 1;
    let wrap_bit = (row[last] >> top_bit) & 1;

    for idx in (1..=last).rev() {
        row[idx] = (row[idx] << 1) | (row[idx - 1] >> 63);
    }
    row[0] = (row[0] << 1) | wrap_bit;
    row[last] &= tail_mask;
}

#[cfg(test)]
mod tests {
    use super::HppGas;
    use crate::reversible::MargolusRule;

    #[test]
    fn swar_margolus_matches_scalar_lut_bit_for_bit_for_hpp_and_critters() {
        for &rule in &[MargolusRule::HppGas, MargolusRule::Critters] {
            for &(w, h) in &[(4usize, 4usize), (16, 16), (64, 64), (130, 66)] {
                let mut swar = HppGas::chamber_expansion(w, h, 0x9988_7766 ^ (w as u64));
                swar = {
                    let mut g = HppGas::with_rule(w, h, rule);
                    for y in 0..h {
                        for x in 0..w {
                            g.set(x, y, swar.get(x, y));
                        }
                    }
                    g
                };
                let mut scalar = swar.clone();

                for _ in 0..12 {
                    swar.step_forward();
                    scalar.step_scalar_reference(false);
                    assert_eq!(
                        swar.hamming_distance(&scalar),
                        0,
                        "forward SWAR != scalar for {rule:?} on {w}x{h}"
                    );
                }
                for _ in 0..12 {
                    swar.step_backward();
                    scalar.step_scalar_reference(true);
                    assert_eq!(
                        swar.hamming_distance(&scalar),
                        0,
                        "backward SWAR != scalar for {rule:?} on {w}x{h}"
                    );
                }
            }
        }
    }

    #[test]
    fn hpp_chamber_expansion_conserves_particles_expands_into_vacuum_and_reverses_exactly() {
        let (width, height) = (128, 128);
        let initial = HppGas::chamber_expansion(width, height, 0xface_feed_2026_0001);
        let n0 = initial.total_particles();
        assert!(n0 > 3500);
        assert_eq!(initial.region_particles((width / 2)..width, 0..height), 0);

        let mut gas = initial.clone();
        for _ in 0..200 {
            gas.step_forward();
            assert_eq!(gas.total_particles(), n0);
        }

        let vacuum_filled = gas.region_particles((width / 2)..width, 0..height);
        assert!(
            vacuum_filled > n0 / 3,
            "gas should expand macroscopically into vacuum chamber, got {vacuum_filled} / {n0}"
        );

        gas.evolve_backward(200);
        assert_eq!(gas.total_particles(), n0);
        assert_eq!(gas.region_particles((width / 2)..width, 0..height), 0);
        assert_eq!(gas.hamming_distance(&initial), 0);
    }

    #[test]
    fn critters_conserves_particles_and_reverses_exactly_on_torus() {
        let mut init = HppGas::with_rule(64, 64, MargolusRule::Critters);
        let seed_gas = HppGas::chamber_expansion(64, 64, 0xabcd_ef01);
        for y in 0..64 {
            for x in 0..64 {
                init.set(x, y, seed_gas.get(x, y));
            }
        }
        let n0 = init.total_particles();
        let mut g = init.clone();
        for _ in 0..100 {
            g.step_forward();
            assert_eq!(g.total_particles(), n0);
        }
        g.evolve_backward(100);
        assert_eq!(g.hamming_distance(&init), 0);
    }
}
