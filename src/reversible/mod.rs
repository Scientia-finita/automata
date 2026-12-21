// Copyright 2026 Zuhal Karadavut
// SPDX-License-Identifier: Apache-2.0

//! Exact microscopic reversible cellular automata and 2D Margolus block lattice gases.
//!
//! All state updates in this module operate strictly over integer and bit-packed words (`0` floats),
//! guaranteeing exact microscopic bijectivity (`step_backward(step_forward(s)) == s`) and exact
//! discrete conservation laws across arbitrarily long trajectories.

use serde::{Deserialize, Serialize};

use crate::elementary::{step_elementary, BitRow};

/// Clockwise 2x2 Margolus lookup table for genuine Toffoli-Margolus HPP lattice gas
/// (`ul | (ur << 1) | (dl << 2) | (dr << 3)`), applied on even partitions during forward steps.
///
/// Rotates every block 90 degrees clockwise except head-on two-particle collisions (`6` and `9`),
/// which remain unrotated so opposing East+West pairs scatter orthogonally into North+South pairs.
pub const HPP_MARGOLUS_LUT: [u8; 16] = [0, 2, 8, 10, 1, 3, 6, 11, 4, 9, 12, 14, 5, 7, 13, 15];

/// Counter-clockwise 2x2 Margolus lookup table (exact inverse of [`HPP_MARGOLUS_LUT`]), applied
/// on odd partitions during forward steps so free particles stream axially along `(+/-2, 0)` and `(0, +/-2)`.
pub const HPP_MARGOLUS_CCW_LUT: [u8; 16] = [0, 4, 1, 5, 8, 12, 6, 13, 2, 9, 3, 7, 10, 14, 11, 15];

/// Forward lookup table for 2x2 Margolus Critters reversible block cellular automaton.
pub const CRITTERS_FORWARD_LUT: [u8; 16] = [15, 14, 13, 3, 11, 5, 6, 1, 7, 9, 10, 2, 12, 4, 8, 0];

/// Inverse lookup table for 2x2 Margolus Critters reversible block cellular automaton.
pub const CRITTERS_INVERSE_LUT: [u8; 16] = [15, 7, 11, 3, 13, 5, 6, 8, 14, 9, 10, 4, 12, 2, 1, 0];

/// Second-order reversible Fredkin/Takesue 1D cellular automaton:
/// `s_{t+1} = f_rule(s_t) ^ s_{t-1}`.
///
/// For every elementary rule `rule: u8` (`0..=255`), the phase-space map
/// `(curr, prev) = (s_t, s_{t-1}) -> (s_{t+1}, s_t)` is a strict bijection on `{0, 1}^{2N}`.
#[derive(Clone, Debug, Eq, Serialize, Deserialize)]
pub struct SecondOrderAutomaton {
    rule: u8,
    curr: BitRow,
    prev: BitRow,
    scratch: BitRow,
    steps_taken: i64,
}

impl PartialEq for SecondOrderAutomaton {
    fn eq(&self, other: &Self) -> bool {
        self.rule == other.rule
            && self.curr == other.curr
            && self.prev == other.prev
            && self.steps_taken == other.steps_taken
    }
}

impl SecondOrderAutomaton {
    /// Constructs a second-order reversible automaton from phase-space pair `(curr, prev)`.
    ///
    /// # Panics
    ///
    /// Panics if `curr.num_cells() != prev.num_cells()`.
    pub fn new(rule: u8, curr: BitRow, prev: BitRow) -> Self {
        assert_eq!(
            curr.num_cells(),
            prev.num_cells(),
            "curr and prev BitRow lengths must match"
        );
        let scratch = BitRow::zeros(curr.num_cells());
        Self {
            rule,
            curr,
            prev,
            scratch,
            steps_taken: 0,
        }
    }

    /// Returns the underlying elementary rule index (`0..=255`).
    #[inline]
    pub fn rule(&self) -> u8 {
        self.rule
    }

    /// Returns the number of cells in each configuration slice.
    #[inline]
    pub fn num_cells(&self) -> usize {
        self.curr.num_cells()
    }

    /// Returns a reference to the current configuration `s_t`.
    #[inline]
    pub fn curr(&self) -> &BitRow {
        &self.curr
    }

    /// Returns a mutable reference to `s_t` (used to inject controlled single-bit defects).
    #[inline]
    pub fn curr_mut(&mut self) -> &mut BitRow {
        &mut self.curr
    }

    /// Returns a reference to the previous configuration `s_{t-1}`.
    #[inline]
    pub fn prev(&self) -> &BitRow {
        &self.prev
    }

    /// Returns the net signed number of forward minus backward steps executed.
    #[inline]
    pub fn steps_taken(&self) -> i64 {
        self.steps_taken
    }

    /// Advances one reversible step forward: `(s_t, s_{t-1}) -> (f(s_t) ^ s_{t-1}, s_t)`.
    #[inline]
    pub fn step_forward(&mut self) {
        step_elementary(self.rule, &self.curr, &mut self.scratch);
        self.prev.xor_assign(&self.scratch);
        std::mem::swap(&mut self.curr, &mut self.prev);
        self.steps_taken += 1;
    }

    /// Reverses one step backward: `(s_{t+1}, s_t) -> (s_t, f(s_t) ^ s_{t+1})`.
    #[inline]
    pub fn step_backward(&mut self) {
        step_elementary(self.rule, &self.prev, &mut self.scratch);
        self.curr.xor_assign(&self.scratch);
        std::mem::swap(&mut self.curr, &mut self.prev);
        self.steps_taken -= 1;
    }

    /// Applies the exact time-reversal involution `(curr, prev) -> (prev, curr)`.
    ///
    /// Conjugating `evolve_forward(k)` on both sides by `reverse_time_state()` is bitwise
    /// identical to `evolve_backward(k)`.
    #[inline]
    pub fn reverse_time_state(&mut self) {
        std::mem::swap(&mut self.curr, &mut self.prev);
    }

    /// Evolves `steps` iterations forward with zero heap allocations.
    pub fn evolve_forward(&mut self, steps: usize) {
        for _ in 0..steps {
            self.step_forward();
        }
    }

    /// Evolves `steps` iterations backward with zero heap allocations.
    pub fn evolve_backward(&mut self, steps: usize) {
        for _ in 0..steps {
            self.step_backward();
        }
    }

    /// Computes total Hamming distance across the full `2 * num_cells` phase-space microstate.
    ///
    /// # Panics
    ///
    /// Panics if `self.num_cells() != other.num_cells()`.
    pub fn phase_space_hamming_distance(&self, other: &Self) -> usize {
        self.curr.hamming_distance(&other.curr) + self.prev.hamming_distance(&other.prev)
    }
}

/// Reversible 2x2 block cellular automaton rule on an alternating Margolus partition.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum MargolusRule {
    /// Toffoli-Margolus HPP lattice gas with orthogonal 90-degree head-on collisions.
    HppGas,
    /// Margolus Critters reversible glider-supporting block rule.
    Critters,
}

impl MargolusRule {
    /// Returns the 16-state forward 2x2 block lookup table for the given partition parity (`odd_partition`).
    #[inline]
    pub const fn partition_lut(self, odd_partition: bool, inverse: bool) -> [u8; 16] {
        match self {
            Self::HppGas => {
                if odd_partition ^ inverse {
                    HPP_MARGOLUS_CCW_LUT
                } else {
                    HPP_MARGOLUS_LUT
                }
            }
            Self::Critters => {
                if inverse {
                    CRITTERS_INVERSE_LUT
                } else {
                    CRITTERS_FORWARD_LUT
                }
            }
        }
    }
}

pub mod lattice_gas;
pub use lattice_gas::HppGas;

#[cfg(test)]
mod tests {
    use super::{
        SecondOrderAutomaton, CRITTERS_FORWARD_LUT, CRITTERS_INVERSE_LUT, HPP_MARGOLUS_CCW_LUT,
        HPP_MARGOLUS_LUT,
    };
    use crate::elementary::{BitRow, RULE_110, RULE_30};

    #[test]
    fn margolus_lookup_tables_are_exact_bijections() {
        for s in 0u8..16 {
            let hpp_cw = HPP_MARGOLUS_LUT[s as usize];
            assert_eq!(HPP_MARGOLUS_CCW_LUT[hpp_cw as usize], s);
            assert_eq!(hpp_cw.count_ones(), s.count_ones());

            let crit_next = CRITTERS_FORWARD_LUT[s as usize];
            assert_eq!(CRITTERS_INVERSE_LUT[crit_next as usize], s);
        }
    }

    #[test]
    fn second_order_10000_steps_forward_into_chaos_and_backward_has_zero_bit_errors() {
        let num_cells = 4096;
        let init_curr = BitRow::structured_low_entropy(num_cells);
        let init_prev = BitRow::single_seed(num_cells, 0);
        let initial = SecondOrderAutomaton::new(RULE_30, init_curr, init_prev);

        let mut state = initial.clone();
        state.evolve_forward(10_000);
        assert_eq!(state.steps_taken(), 10_000);

        let mid_divergence = state.phase_space_hamming_distance(&initial);
        assert!(
            mid_divergence > 3000,
            "10,000 steps of Rule 30R should thermalize across all 8,192 phase-space bits, got {mid_divergence}"
        );

        state.evolve_backward(10_000);
        assert_eq!(state.steps_taken(), 0);
        assert_eq!(state.phase_space_hamming_distance(&initial), 0);
        assert_eq!(state, initial);
    }

    #[test]
    fn second_order_time_reversal_conjugation_matches_step_backward() {
        let init_curr = BitRow::deterministic_chaotic(512, 0x1234_5678);
        let init_prev = BitRow::structured_low_entropy(512);
        let initial = SecondOrderAutomaton::new(RULE_110, init_curr, init_prev);

        let mut state = initial.clone();
        state.evolve_forward(2_500);
        state.reverse_time_state();
        state.evolve_forward(2_500);
        state.reverse_time_state();

        assert_eq!(state.phase_space_hamming_distance(&initial), 0);
    }
}
