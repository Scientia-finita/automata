// Copyright 2026 Zuhal Karadavut
// SPDX-License-Identifier: Apache-2.0

//! Exhaustive finite-state collision and Landauer bit-erasure accounting (`k_B T ln 2`).

use serde::{Deserialize, Serialize};

use super::landauer_joules_per_bit;
use crate::elementary::eval_elementary_minterms;
use crate::reversible::{HppGas, MargolusRule};

/// Exact state-space collision and Landauer bit-erasure audit over a finite $2^K$-state system.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct LandauerAuditReport {
    pub system_name: String,
    pub state_bits: usize,
    pub total_states: usize,
    pub image_states: usize,
    pub in_degree_collisions: usize,
    pub max_in_degree: usize,
    pub is_bijective: bool,
    pub initial_ensemble_shannon_bits: f64,
    pub post_step_ensemble_shannon_bits: f64,
    pub bits_erased_per_step: f64,
    pub temperature_k: f64,
    pub landauer_min_joules_per_step: f64,
    pub landauer_min_zeptojoules_per_step: f64,
}

/// Exhaustively audits a deterministic transition map `step_fn: usize -> usize` on all
/// `2^state_bits` microstates (`1 <= state_bits <= 20`).
///
/// # Panics
///
/// Panics if `state_bits == 0`, `state_bits > 20`, or `step_fn` returns an out-of-range index.
pub fn audit_finite_state_map<F>(
    system_name: &str,
    state_bits: usize,
    temperature_k: f64,
    mut step_fn: F,
) -> LandauerAuditReport
where
    F: FnMut(usize) -> usize,
{
    assert!(
        (1..=20).contains(&state_bits),
        "state_bits ({state_bits}) must be in 1..=20"
    );
    let total_states = 1usize << state_bits;
    let mut in_degree = vec![0u32; total_states];

    for state in 0..total_states {
        let next = step_fn(state);
        assert!(
            next < total_states,
            "transition output {next} exceeds state space {total_states}"
        );
        in_degree[next] += 1;
    }

    let mut image_states = 0usize;
    let mut max_in_degree = 0usize;
    let mut weighted_preimage_log = 0.0_f64;

    for &deg in &in_degree {
        if deg > 0 {
            image_states += 1;
            let d = deg as usize;
            max_in_degree = max_in_degree.max(d);
            if d > 1 {
                let d_f64 = d as f64;
                weighted_preimage_log += d_f64 * d_f64.log2();
            }
        }
    }

    let in_degree_collisions = total_states - image_states;
    let is_bijective = in_degree_collisions == 0;
    let initial_bits = state_bits as f64;
    let bits_erased = if is_bijective {
        0.0
    } else {
        weighted_preimage_log / (total_states as f64)
    };
    let post_step_bits = initial_bits - bits_erased;
    let joules = bits_erased * landauer_joules_per_bit(temperature_k);

    LandauerAuditReport {
        system_name: system_name.to_owned(),
        state_bits,
        total_states,
        image_states,
        in_degree_collisions,
        max_in_degree,
        is_bijective,
        initial_ensemble_shannon_bits: initial_bits,
        post_step_ensemble_shannon_bits: post_step_bits,
        bits_erased_per_step: bits_erased,
        temperature_k,
        landauer_min_joules_per_step: joules,
        landauer_min_zeptojoules_per_step: joules * 1.0e21,
    }
}

/// Evaluates one step of elementary `rule` on an `n_cells`-bit ring (`3 <= n_cells <= 20`)
/// directly inside a single `u64` register.
#[inline]
pub fn step_elementary_ring_u64(rule: u8, state: u64, n_cells: usize) -> u64 {
    let mask = (1u64 << n_cells) - 1;
    let c = state & mask;
    let left = ((c << 1) | ((c >> (n_cells - 1)) & 1)) & mask;
    let right = ((c >> 1) | ((c & 1) << (n_cells - 1))) & mask;
    eval_elementary_minterms(rule, left, c, right) & mask
}

/// Audits exact state-space collisions and Landauer dissipation of elementary `rule` on an
/// `n_cells`-cell ring (`3 <= n_cells <= 20`).
///
/// # Panics
///
/// Panics if `n_cells < 3` or `n_cells > 20`.
pub fn audit_elementary_ring_landauer(
    rule: u8,
    n_cells: usize,
    temperature_k: f64,
) -> LandauerAuditReport {
    assert!(
        (3..=20).contains(&n_cells),
        "n_cells ({n_cells}) must satisfy 3 <= n_cells <= 20"
    );
    audit_finite_state_map(
        &format!("Elementary Rule {rule} ({n_cells}-cell ring)"),
        n_cells,
        temperature_k,
        |state| {
            usize::try_from(step_elementary_ring_u64(rule, state as u64, n_cells))
                .expect("ring state fits in usize")
        },
    )
}

/// Audits exact state-space bijectivity and zero Landauer dissipation of second-order reversible
/// `rule` (`s_{t+1} = f_rule(s_t) ^ s_{t-1}`) on an `n_cells`-cell ring (`3 <= n_cells <= 10`,
/// so phase space has `2 * n_cells <= 20` bits).
///
/// # Panics
///
/// Panics if `n_cells < 3` or `n_cells > 10`.
pub fn audit_second_order_ring_landauer(
    rule: u8,
    n_cells: usize,
    temperature_k: f64,
) -> LandauerAuditReport {
    assert!(
        (3..=10).contains(&n_cells),
        "n_cells ({n_cells}) must satisfy 3 <= n_cells <= 10"
    );
    let mask = (1u64 << n_cells) - 1;
    audit_finite_state_map(
        &format!(
            "Reversible Second-Order Rule {rule}R ({n_cells}-cell ring, {} phase bits)",
            2 * n_cells
        ),
        2 * n_cells,
        temperature_k,
        |packed| {
            let p = packed as u64;
            let curr = p & mask;
            let prev = (p >> n_cells) & mask;
            let next = step_elementary_ring_u64(rule, curr, n_cells) ^ prev;
            usize::try_from(next | (curr << n_cells)).expect("phase state fits in usize")
        },
    )
}

/// Audits all $2^{16} = 65{,}536$ microstates of a `4 x 4` 2D periodic Margolus torus under `rule`.
pub fn audit_margolus_4x4_landauer(rule: MargolusRule, temperature_k: f64) -> LandauerAuditReport {
    let label = match rule {
        MargolusRule::HppGas => "Reversible 2D Margolus HppGas (4x4 torus, 16 bits)",
        MargolusRule::Critters => "Reversible 2D Margolus Critters (4x4 torus, 16 bits)",
    };
    audit_finite_state_map(label, 16, temperature_k, |state| {
        let s16 = u16::try_from(state & 0xFFFF).unwrap_or(0);
        let mut gas = HppGas::from_u16_torus4x4(s16, rule);
        gas.step_forward();
        usize::from(gas.to_u16_torus4x4())
    })
}

/// Builds a comparative suite of reversible vs irreversible Landauer audits on `ring_cells`-bit
/// (`3 <= ring_cells <= 20`) state spaces at `temperature_k`.
///
/// # Panics
///
/// Panics if `ring_cells < 6` or `ring_cells > 20` or `!ring_cells.is_multiple_of(2)`.
pub fn standard_landauer_comparison_table(
    ring_cells: usize,
    temperature_k: f64,
) -> Vec<LandauerAuditReport> {
    assert!(
        (6..=20).contains(&ring_cells) && ring_cells.is_multiple_of(2),
        "ring_cells ({ring_cells}) must be an even integer in 6..=20"
    );
    let half_cells = ring_cells / 2;
    vec![
        audit_elementary_ring_landauer(204, ring_cells, temperature_k),
        audit_elementary_ring_landauer(170, ring_cells, temperature_k),
        audit_second_order_ring_landauer(30, half_cells, temperature_k),
        audit_second_order_ring_landauer(110, half_cells, temperature_k),
        audit_margolus_4x4_landauer(MargolusRule::HppGas, temperature_k),
        audit_margolus_4x4_landauer(MargolusRule::Critters, temperature_k),
        audit_elementary_ring_landauer(30, ring_cells, temperature_k),
        audit_elementary_ring_landauer(110, ring_cells, temperature_k),
        audit_elementary_ring_landauer(90, ring_cells, temperature_k),
        audit_elementary_ring_landauer(0, ring_cells, temperature_k),
    ]
}

#[cfg(test)]
mod tests {
    use super::{
        audit_elementary_ring_landauer, audit_margolus_4x4_landauer,
        audit_second_order_ring_landauer, step_elementary_ring_u64,
    };
    use crate::elementary::{step_elementary, BitRow, RULE_110, RULE_30, RULE_90};
    use crate::reversible::MargolusRule;
    use crate::thermodynamics::DEFAULT_TEMPERATURE_K;

    #[test]
    fn u64_ring_fast_evaluator_matches_bitrow_step_elementary() {
        let n = 13usize;
        let mut out = BitRow::zeros(n);
        for &rule in &[0u8, RULE_30, RULE_90, RULE_110, 170, 204, 255] {
            for state in (0u64..(1u64 << n)).step_by(37) {
                let row = BitRow::from_u64_ring(state, n);
                step_elementary(rule, &row, &mut out);
                assert_eq!(step_elementary_ring_u64(rule, state, n), out.words()[0]);
            }
        }
    }

    #[test]
    fn landauer_counter_proves_zero_erasure_for_bijections_and_positive_for_irreversible_rules() {
        let rev_shift = audit_elementary_ring_landauer(170, 14, DEFAULT_TEMPERATURE_K);
        assert!(rev_shift.is_bijective);
        assert_eq!(rev_shift.in_degree_collisions, 0);
        assert_eq!(rev_shift.bits_erased_per_step, 0.0);
        assert_eq!(rev_shift.landauer_min_joules_per_step, 0.0);

        let rev_30r = audit_second_order_ring_landauer(RULE_30, 7, DEFAULT_TEMPERATURE_K);
        assert!(rev_30r.is_bijective);
        assert_eq!(rev_30r.in_degree_collisions, 0);
        assert_eq!(rev_30r.bits_erased_per_step, 0.0);

        let rev_hpp = audit_margolus_4x4_landauer(MargolusRule::HppGas, DEFAULT_TEMPERATURE_K);
        assert!(rev_hpp.is_bijective);
        assert_eq!(rev_hpp.in_degree_collisions, 0);
        assert_eq!(rev_hpp.bits_erased_per_step, 0.0);

        let rev_critters =
            audit_margolus_4x4_landauer(MargolusRule::Critters, DEFAULT_TEMPERATURE_K);
        assert!(rev_critters.is_bijective);
        assert_eq!(rev_critters.in_degree_collisions, 0);
        assert_eq!(rev_critters.bits_erased_per_step, 0.0);

        let rule30_audit = audit_elementary_ring_landauer(RULE_30, 14, DEFAULT_TEMPERATURE_K);
        assert!(!rule30_audit.is_bijective);
        assert!(rule30_audit.in_degree_collisions > 0);
        assert!(rule30_audit.bits_erased_per_step > 0.0);
        assert!(rule30_audit.landauer_min_joules_per_step > 0.0);

        let rule110_audit = audit_elementary_ring_landauer(RULE_110, 14, DEFAULT_TEMPERATURE_K);
        assert!(!rule110_audit.is_bijective);
        assert!(rule110_audit.in_degree_collisions > 0);
        assert!(rule110_audit.bits_erased_per_step > 0.0);

        let rule90_audit = audit_elementary_ring_landauer(RULE_90, 14, DEFAULT_TEMPERATURE_K);
        assert_eq!(rule90_audit.max_in_degree, 4);
        assert!((rule90_audit.bits_erased_per_step - 2.0).abs() < 1e-12);

        let zero_rule_audit = audit_elementary_ring_landauer(0, 14, DEFAULT_TEMPERATURE_K);
        assert_eq!(zero_rule_audit.image_states, 1);
        assert_eq!(zero_rule_audit.in_degree_collisions, (1 << 14) - 1);
        assert!((zero_rule_audit.bits_erased_per_step - 14.0).abs() < 1e-12);
    }
}
