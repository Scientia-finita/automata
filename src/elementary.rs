// Copyright 2026 Zuhal Karadavut
// SPDX-License-Identifier: Apache-2.0

//! Word-parallel 64-cells-per-`u64` elementary cellular automata and causal light-cone analysis.

use serde::{Deserialize, Serialize};

/// Wolfram Rule 30: chaotic aperiodic generator `left ^ (center | right)`.
pub const RULE_30: u8 = 30;
/// Wolfram Rule 90: additive Sierpinski parity rule `left ^ right`.
pub const RULE_90: u8 = 90;
/// Wolfram Rule 110: Turing-complete glider rule `(center | right) & !(left & center & right)`.
pub const RULE_110: u8 = 110;
/// Wolfram Rule 150: three-cell linear parity rule `left ^ center ^ right`.
pub const RULE_150: u8 = 150;
/// Wolfram Rule 184: number-conserving asymmetric exclusion / traffic flow rule.
pub const RULE_184: u8 = 184;

/// Deterministic `SplitMix64` stream for reproducible initial conditions without external RNGs.
#[inline]
pub(crate) fn splitmix64_next(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

/// Bit-packed 1D ring of binary cells stored at 64 cells per `u64` word.
///
/// Cell `x` (`0 <= x < num_cells`) resides at bit `x % 64` of `words[x / 64]`.
/// Unused high bits in the final word (when `num_cells % 64 != 0`) are strictly zero.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct BitRow {
    words: Vec<u64>,
    num_cells: usize,
}

impl BitRow {
    /// Creates an all-zero ring of `num_cells` cells.
    ///
    /// # Panics
    ///
    /// Panics if `num_cells < 3`.
    pub fn zeros(num_cells: usize) -> Self {
        assert!(num_cells >= 3, "BitRow requires at least 3 cells");
        let num_words = num_cells.div_ceil(64);
        Self {
            words: vec![0u64; num_words],
            num_cells,
        }
    }

    /// Creates a ring with a single `1` bit at `seed_index` and `0` elsewhere.
    ///
    /// # Panics
    ///
    /// Panics if `num_cells < 3` or `seed_index >= num_cells`.
    pub fn single_seed(num_cells: usize, seed_index: usize) -> Self {
        assert!(seed_index < num_cells, "seed_index out of bounds");
        let mut row = Self::zeros(num_cells);
        row.set(seed_index, true);
        row
    }

    /// Creates a ring of `num_cells` (`3 <= num_cells <= 64`) from the low bits of `bits_word`.
    ///
    /// # Panics
    ///
    /// Panics if `num_cells < 3` or `num_cells > 64`.
    pub fn from_u64_ring(bits_word: u64, num_cells: usize) -> Self {
        assert!(
            (3..=64).contains(&num_cells),
            "from_u64_ring requires 3 <= num_cells <= 64"
        );
        let mut row = Self {
            words: vec![bits_word],
            num_cells,
        };
        row.mask_tail();
        row
    }

    /// Creates a ring from a slice of booleans.
    ///
    /// # Panics
    ///
    /// Panics if `bits.len() < 3`.
    pub fn from_bits(bits: &[bool]) -> Self {
        let mut row = Self::zeros(bits.len());
        for (idx, &val) in bits.iter().enumerate() {
            if val {
                row.set(idx, true);
            }
        }
        row
    }

    /// Generates a deterministic pseudorandom bit pattern seeded by `seed`.
    ///
    /// # Panics
    ///
    /// Panics if `num_cells < 3`.
    pub fn deterministic_chaotic(num_cells: usize, seed: u64) -> Self {
        let mut row = Self::zeros(num_cells);
        let mut state = seed;
        for word in &mut row.words {
            *word = splitmix64_next(&mut state);
        }
        row.mask_tail();
        row
    }

    /// Generates a low-entropy structured periodic block pattern (localized packet in left 1/8th).
    ///
    /// # Panics
    ///
    /// Panics if `num_cells < 3`.
    pub fn structured_low_entropy(num_cells: usize) -> Self {
        let mut row = Self::zeros(num_cells);
        let active_span = (num_cells / 8).max(3);
        for idx in 0..active_span {
            if idx % 3 != 1 {
                row.set(idx, true);
            }
        }
        row
    }

    /// Returns the number of logical cells on the ring.
    #[inline]
    pub fn num_cells(&self) -> usize {
        self.num_cells
    }

    /// Returns the underlying packed `u64` words.
    #[inline]
    pub fn words(&self) -> &[u64] {
        &self.words
    }

    /// Reads the state of cell `index`.
    ///
    /// # Panics
    ///
    /// Panics if `index >= self.num_cells()`.
    #[inline]
    pub fn get(&self, index: usize) -> bool {
        assert!(index < self.num_cells, "cell index out of bounds");
        ((self.words[index / 64] >> (index % 64)) & 1) != 0
    }

    /// Writes `value` into cell `index`.
    ///
    /// # Panics
    ///
    /// Panics if `index >= self.num_cells()`.
    #[inline]
    pub fn set(&mut self, index: usize, value: bool) {
        assert!(index < self.num_cells, "cell index out of bounds");
        let mask = 1u64 << (index % 64);
        if value {
            self.words[index / 64] |= mask;
        } else {
            self.words[index / 64] &= !mask;
        }
    }

    /// Toggles cell `index` via single-bit XOR.
    ///
    /// # Panics
    ///
    /// Panics if `index >= self.num_cells()`.
    #[inline]
    pub fn flip(&mut self, index: usize) {
        assert!(index < self.num_cells, "cell index out of bounds");
        self.words[index / 64] ^= 1u64 << (index % 64);
    }

    /// Counts the total number of `1` cells across the entire ring.
    #[inline]
    pub fn count_ones(&self) -> usize {
        self.words
            .iter()
            .copied()
            .map(|w| w.count_ones() as usize)
            .sum()
    }

    /// Computes the exact Hamming distance against `other`.
    ///
    /// # Panics
    ///
    /// Panics if `self.num_cells() != other.num_cells()`.
    #[inline]
    pub fn hamming_distance(&self, other: &Self) -> usize {
        assert_eq!(self.num_cells, other.num_cells, "BitRow length mismatch");
        self.words
            .iter()
            .zip(&other.words)
            .map(|(&lhs, &rhs)| (lhs ^ rhs).count_ones() as usize)
            .sum()
    }

    /// Applies word-parallel in-place bitwise XOR `self ^= other`.
    ///
    /// # Panics
    ///
    /// Panics if `self.num_cells() != other.num_cells()`.
    #[inline]
    pub fn xor_assign(&mut self, other: &Self) {
        assert_eq!(self.num_cells, other.num_cells, "BitRow length mismatch");
        for (dst, &src) in self.words.iter_mut().zip(&other.words) {
            *dst ^= src;
        }
    }

    /// Unpacks the ring into `0` / `1` bytes for inspection or serialization.
    pub fn to_bytes_01(&self) -> Vec<u8> {
        (0..self.num_cells)
            .map(|idx| u8::from(self.get(idx)))
            .collect()
    }

    #[inline]
    fn tail_mask(&self) -> u64 {
        let rem = self.num_cells % 64;
        if rem == 0 {
            u64::MAX
        } else {
            (1u64 << rem) - 1
        }
    }

    #[inline]
    pub(crate) fn mask_tail(&mut self) {
        let mask = self.tail_mask();
        if let Some(last) = self.words.last_mut() {
            *last &= mask;
        }
    }
}

/// Fast-path 64-cell SWAR evaluator for Wolfram Rule 30 (`left ^ (center | right)`).
#[inline]
pub const fn eval_rule_30_word(left: u64, center: u64, right: u64) -> u64 {
    left ^ (center | right)
}

#[inline]
const fn expand_rule_masks(rule: u8) -> [u64; 8] {
    [
        0u64.wrapping_sub(((rule) & 1) as u64),
        0u64.wrapping_sub(((rule >> 1) & 1) as u64),
        0u64.wrapping_sub(((rule >> 2) & 1) as u64),
        0u64.wrapping_sub(((rule >> 3) & 1) as u64),
        0u64.wrapping_sub(((rule >> 4) & 1) as u64),
        0u64.wrapping_sub(((rule >> 5) & 1) as u64),
        0u64.wrapping_sub(((rule >> 6) & 1) as u64),
        0u64.wrapping_sub(((rule >> 7) & 1) as u64),
    ]
}

#[inline]
const fn eval_with_masks(masks: &[u64; 8], left: u64, center: u64, right: u64) -> u64 {
    let nl = !left;
    let nc = !center;
    let nr = !right;
    (nl & nc & nr & masks[0])
        | (nl & nc & right & masks[1])
        | (nl & center & nr & masks[2])
        | (nl & center & right & masks[3])
        | (left & nc & nr & masks[4])
        | (left & nc & right & masks[5])
        | (left & center & nr & masks[6])
        | (left & center & right & masks[7])
}

/// Evaluates all 64 cells of any Wolfram elementary rule `rule` (`0..=255`) via branchless
/// 8-minterm boolean truth-table decomposition.
#[inline]
pub const fn eval_elementary_minterms(rule: u8, left: u64, center: u64, right: u64) -> u64 {
    let masks = expand_rule_masks(rule);
    eval_with_masks(&masks, left, center, right)
}

#[inline]
fn eval_rule_dispatch(rule: u8, masks: &[u64; 8], left: u64, center: u64, right: u64) -> u64 {
    match rule {
        0 => 0,
        255 => u64::MAX,
        RULE_30 => eval_rule_30_word(left, center, right),
        RULE_90 => left ^ right,
        RULE_110 => (center | right) & !(left & center & right),
        RULE_150 => left ^ center ^ right,
        RULE_184 => (left & !center) | (center & right),
        _ => eval_with_masks(masks, left, center, right),
    }
}

fn step_aligned_words<F>(src: &[u64], dst: &mut [u64], mut eval: F)
where
    F: FnMut(u64, u64, u64) -> u64,
{
    let n = src.len();
    if n == 1 {
        let c = src[0];
        let left = c.rotate_left(1);
        let right = c.rotate_right(1);
        dst[0] = eval(left, c, right);
        return;
    }

    let c0 = src[0];
    dst[0] = eval(
        (c0 << 1) | (src[n - 1] >> 63),
        c0,
        (c0 >> 1) | (src[1] << 63),
    );

    for idx in 1..(n - 1) {
        let c = src[idx];
        let left = (c << 1) | (src[idx - 1] >> 63);
        let right = (c >> 1) | (src[idx + 1] << 63);
        dst[idx] = eval(left, c, right);
    }

    let clast = src[n - 1];
    dst[n - 1] = eval(
        (clast << 1) | (src[n - 2] >> 63),
        clast,
        (clast >> 1) | (src[0] << 63),
    );
}

/// Evaluates one synchronous time step of elementary rule `rule` across `row` into `out`
/// at 64 cells per `u64` word using SWAR bitwise shifts and boolean algebra.
///
/// # Panics
///
/// Panics if `row.num_cells() != out.num_cells()`.
pub fn step_elementary(rule: u8, row: &BitRow, out: &mut BitRow) {
    assert_eq!(
        row.num_cells, out.num_cells,
        "input and output BitRow lengths must match"
    );

    let rem = row.num_cells % 64;
    if rem == 0 {
        match rule {
            RULE_30 => step_aligned_words(&row.words, &mut out.words, eval_rule_30_word),
            RULE_90 => step_aligned_words(&row.words, &mut out.words, |l, _, r| l ^ r),
            RULE_110 => {
                step_aligned_words(&row.words, &mut out.words, |l, c, r| (c | r) & !(l & c & r));
            }
            RULE_150 => step_aligned_words(&row.words, &mut out.words, |l, c, r| l ^ c ^ r),
            RULE_184 => {
                step_aligned_words(&row.words, &mut out.words, |l, c, r| (l & !c) | (c & r));
            }
            _ => {
                let masks = expand_rule_masks(rule);
                step_aligned_words(&row.words, &mut out.words, |l, c, r| {
                    eval_with_masks(&masks, l, c, r)
                });
            }
        }
        return;
    }

    let masks = expand_rule_masks(rule);
    let n = row.words.len();
    let tail_mask = row.tail_mask();

    if n == 1 {
        let c = row.words[0] & tail_mask;
        let left = ((c << 1) | ((c >> (rem - 1)) & 1)) & tail_mask;
        let right = ((c >> 1) | ((c & 1) << (rem - 1))) & tail_mask;
        out.words[0] = eval_rule_dispatch(rule, &masks, left, c, right) & tail_mask;
        return;
    }

    let last = n - 1;
    let c0 = row.words[0];
    let left0 = (c0 << 1) | ((row.words[last] >> (rem - 1)) & 1);
    let right0 = (c0 >> 1) | (row.words[1] << 63);
    out.words[0] = eval_rule_dispatch(rule, &masks, left0, c0, right0);

    for idx in 1..last {
        let c = row.words[idx];
        let left = (c << 1) | (row.words[idx - 1] >> 63);
        let right = (c >> 1) | (row.words[idx + 1] << 63);
        out.words[idx] = eval_rule_dispatch(rule, &masks, left, c, right);
    }

    let clast = row.words[last] & tail_mask;
    let left_last = ((clast << 1) | (row.words[last - 1] >> 63)) & tail_mask;
    let right_last = ((clast >> 1) | ((row.words[0] & 1) << (rem - 1))) & tail_mask;
    out.words[last] = eval_rule_dispatch(rule, &masks, left_last, clast, right_last) & tail_mask;
}

/// Scalar cell-by-cell reference evaluator for `rule` used as a verification oracle and
/// baseline throughput reference.
///
/// # Panics
///
/// Panics if `row.num_cells() != out.num_cells()`.
pub fn step_elementary_scalar(rule: u8, row: &BitRow, out: &mut BitRow) {
    assert_eq!(
        row.num_cells, out.num_cells,
        "input and output BitRow lengths must match"
    );
    out.words.fill(0);
    let n = row.num_cells;
    for idx in 0..n {
        let left_idx = if idx == 0 { n - 1 } else { idx - 1 };
        let right_idx = if idx + 1 == n { 0 } else { idx + 1 };
        let pattern = (u8::from(row.get(left_idx)) << 2)
            | (u8::from(row.get(idx)) << 1)
            | u8::from(row.get(right_idx));
        if ((rule >> pattern) & 1) != 0 {
            out.set(idx, true);
        }
    }
}

/// Extracts the first `num_samples` center-column bits of Wolfram Rule 30 starting from a
/// single `1` seed cell (`OEIS A051023`: `1, 1, 0, 1, 1, 1, 0, 0, 1, 1, ...`).
pub fn rule30_center_column(num_samples: usize) -> Vec<u8> {
    if num_samples == 0 {
        return Vec::new();
    }
    let min_width = 2 * num_samples + 8;
    let aligned_cells = min_width.div_ceil(64) * 64;
    let center = aligned_cells / 2;

    let mut curr = BitRow::single_seed(aligned_cells, center);
    let mut next = BitRow::zeros(aligned_cells);
    let mut column = Vec::with_capacity(num_samples);

    for step in 0..num_samples {
        column.push(u8::from(curr.get(center)));
        if step + 1 < num_samples {
            step_elementary(RULE_30, &curr, &mut next);
            std::mem::swap(&mut curr, &mut next);
        }
    }
    column
}

/// Snapshot of causal perturbation spread at a single discrete time step.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct PerturbationSample {
    pub step: usize,
    pub hamming_divergence: usize,
    pub left_extent: usize,
    pub right_extent: usize,
    pub left_speed: f64,
    pub right_speed: f64,
}

/// Empirical causal light-cone report for a 1-bit flip at `(t = 0, x = origin_cell)`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct PerturbationConeReport {
    pub rule: u8,
    pub num_cells: usize,
    pub steps: usize,
    pub origin_cell: usize,
    pub max_left_speed: f64,
    pub max_right_speed: f64,
    pub final_left_speed: f64,
    pub final_right_speed: f64,
    pub final_hamming_divergence: usize,
    pub light_cone_violations: usize,
    pub samples: Vec<PerturbationSample>,
}

/// Flips one cell at `origin_cell` in `initial`, evolves both trajectories for `steps`,
/// and measures exact left/right wavefront propagation speeds and XOR Hamming divergence.
///
/// # Panics
///
/// Panics if `origin_cell >= initial.num_cells()`, `initial.num_cells() <= 2 * steps`,
/// or `sample_stride == 0`.
pub fn perturbation_cone(
    rule: u8,
    initial: &BitRow,
    origin_cell: usize,
    steps: usize,
    sample_stride: usize,
) -> PerturbationConeReport {
    let n = initial.num_cells();
    assert!(origin_cell < n, "origin_cell out of bounds");
    assert!(
        n > 2 * steps,
        "ring size ({n}) must exceed 2 * steps ({}) to prevent periodic cone wraparound",
        2 * steps
    );
    assert!(sample_stride >= 1, "sample_stride must be at least 1");

    let mut ref_curr = initial.clone();
    let mut ref_next = BitRow::zeros(n);
    let mut pert_curr = initial.clone();
    pert_curr.flip(origin_cell);
    let mut pert_next = BitRow::zeros(n);

    let half_ring = n / 2;
    let mut max_left_speed = 0.0_f64;
    let mut max_right_speed = 0.0_f64;
    let mut final_left_speed = 0.0_f64;
    let mut final_right_speed = 0.0_f64;
    let mut final_hamming = 1usize;
    let mut violations = 0usize;
    let mut samples = Vec::new();

    for step in 1..=steps {
        step_elementary(rule, &ref_curr, &mut ref_next);
        step_elementary(rule, &pert_curr, &mut pert_next);
        std::mem::swap(&mut ref_curr, &mut ref_next);
        std::mem::swap(&mut pert_curr, &mut pert_next);

        let mut hamming = 0usize;
        let mut left_extent = 0usize;
        let mut right_extent = 0usize;

        for (word_idx, (&rw, &pw)) in ref_curr.words.iter().zip(&pert_curr.words).enumerate() {
            let mut diff = rw ^ pw;
            hamming += diff.count_ones() as usize;
            while diff != 0 {
                let bit_offset = diff.trailing_zeros() as usize;
                let cell_idx = word_idx * 64 + bit_offset;
                let clockwise = (cell_idx + n - origin_cell) % n;
                if clockwise <= half_ring {
                    right_extent = right_extent.max(clockwise);
                    if clockwise > step {
                        violations += 1;
                    }
                } else {
                    let counter_clockwise = n - clockwise;
                    left_extent = left_extent.max(counter_clockwise);
                    if counter_clockwise > step {
                        violations += 1;
                    }
                }
                diff &= diff - 1;
            }
        }

        let left_speed = left_extent as f64 / step as f64;
        let right_speed = right_extent as f64 / step as f64;
        max_left_speed = max_left_speed.max(left_speed);
        max_right_speed = max_right_speed.max(right_speed);
        final_left_speed = left_speed;
        final_right_speed = right_speed;
        final_hamming = hamming;

        if step == 1 || step.is_multiple_of(sample_stride) || step == steps {
            samples.push(PerturbationSample {
                step,
                hamming_divergence: hamming,
                left_extent,
                right_extent,
                left_speed,
                right_speed,
            });
        }
    }

    PerturbationConeReport {
        rule,
        num_cells: n,
        steps,
        origin_cell,
        max_left_speed,
        max_right_speed,
        final_left_speed,
        final_right_speed,
        final_hamming_divergence: final_hamming,
        light_cone_violations: violations,
        samples,
    }
}

#[cfg(test)]
mod tests {
    use super::{
        eval_elementary_minterms, eval_rule_30_word, perturbation_cone, rule30_center_column,
        splitmix64_next, step_elementary, step_elementary_scalar, BitRow, RULE_110, RULE_150,
        RULE_184, RULE_30, RULE_90,
    };

    #[test]
    fn all_256_elementary_rules_match_scalar_oracle_aligned_and_unaligned() {
        for &length in &[16usize, 64, 73, 131, 192] {
            let initial = BitRow::deterministic_chaotic(length, 0x2026_1201 ^ (length as u64));
            let mut swar_out = BitRow::zeros(length);
            let mut scalar_out = BitRow::zeros(length);

            for rule in 0..=u8::MAX {
                step_elementary(rule, &initial, &mut swar_out);
                step_elementary_scalar(rule, &initial, &mut scalar_out);
                assert_eq!(
                    swar_out, scalar_out,
                    "SWAR mismatch against scalar reference for rule {rule} at length {length}"
                );
            }
        }
    }

    #[test]
    fn fast_path_expressions_match_8_minterm_decomposition() {
        let mut seed = 0xdead_beef_cafe_babe;
        for _ in 0..256 {
            let l = splitmix64_next(&mut seed);
            let c = splitmix64_next(&mut seed);
            let r = splitmix64_next(&mut seed);

            assert_eq!(
                eval_rule_30_word(l, c, r),
                eval_elementary_minterms(RULE_30, l, c, r)
            );
            assert_eq!(l ^ r, eval_elementary_minterms(RULE_90, l, c, r));
            assert_eq!(
                (c | r) & !(l & c & r),
                eval_elementary_minterms(RULE_110, l, c, r)
            );
            assert_eq!(l ^ c ^ r, eval_elementary_minterms(RULE_150, l, c, r));
            assert_eq!(
                (l & !c) | (c & r),
                eval_elementary_minterms(RULE_184, l, c, r)
            );
        }
    }

    #[test]
    fn rule30_center_column_matches_oeis_a051023() {
        let expected = [1u8, 1, 0, 1, 1, 1, 0, 0, 1, 1, 0, 0, 0, 1, 0, 1, 1, 0, 0, 1];
        let observed = rule30_center_column(expected.len());
        assert_eq!(observed, expected);
    }

    #[test]
    fn causal_perturbation_cone_strictly_obeys_c_le_1_across_thousands_of_steps() {
        let num_cells = 4096;
        let steps = 1500;
        let background = BitRow::deterministic_chaotic(num_cells, 0x517c_c1b7_2722_0a95);
        let report = perturbation_cone(RULE_30, &background, num_cells / 2, steps, 250);

        assert_eq!(report.light_cone_violations, 0);
        assert!(report.max_left_speed <= 1.0);
        assert!(report.max_right_speed <= 1.0);
        assert!((report.final_right_speed - 1.0).abs() < 1e-12);
        assert!(report.final_left_speed > 0.10 && report.final_left_speed < 0.60);
        assert!(report.final_hamming_divergence > 500);
    }
}
