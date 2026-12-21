// Copyright 2026 Zuhal Karadavut
// SPDX-License-Identifier: Apache-2.0

//! `finitum-automata`: 64-cells-per-`u64` SWAR elementary, second-order reversible, and
//! 2D Margolus block lattice-gas cellular automata with exact finitary thermodynamics.

pub mod elementary;
pub mod reversible;
pub mod sha256;
pub mod thermodynamics;

pub use elementary::{
    eval_elementary_minterms, eval_rule_30_word, perturbation_cone, rule30_center_column,
    step_elementary, step_elementary_scalar, BitRow, PerturbationConeReport, PerturbationSample,
    RULE_110, RULE_150, RULE_184, RULE_30, RULE_90,
};
pub use reversible::{
    HppGas, MargolusRule, SecondOrderAutomaton, CRITTERS_FORWARD_LUT, CRITTERS_INVERSE_LUT,
    HPP_MARGOLUS_CCW_LUT, HPP_MARGOLUS_LUT,
};
pub use sha256::{sha256_bytes, sha256_hex};
pub use thermodynamics::{
    audit_elementary_ring_landauer, audit_finite_state_map, audit_margolus_4x4_landauer,
    audit_second_order_ring_landauer, binary_entropy_bits, binomial_u64, bitrow_coarse_entropy,
    coarse_entropy_from_counts, gas_coarse_entropy, landauer_joules_per_bit,
    loschmidt_1d_experiment, loschmidt_chamber_experiment, standard_landauer_comparison_table,
    step_elementary_ring_u64, CoarseEntropyMetrics, EntropyTrajectoryPoint, LandauerAuditReport,
    Loschmidt1DReport, LoschmidtChamberReport, BOLTZMANN_CONSTANT_J_PER_K, DEFAULT_TEMPERATURE_K,
};

#[cfg(feature = "python")]
mod python_ext {
    use pyo3::prelude::*;

    use crate::elementary::{rule30_center_column, BitRow};
    use crate::reversible::SecondOrderAutomaton;
    use crate::thermodynamics::{audit_elementary_ring_landauer, DEFAULT_TEMPERATURE_K};

    #[pyfunction]
    fn py_rule30_center_column(num_samples: usize) -> Vec<u8> {
        rule30_center_column(num_samples)
    }

    #[pyfunction]
    fn py_reversible_roundtrip_errors(rule: u8, num_cells: usize, steps: usize) -> usize {
        let initial = SecondOrderAutomaton::new(
            rule,
            BitRow::structured_low_entropy(num_cells),
            BitRow::single_seed(num_cells, 0),
        );
        let mut runner = initial.clone();
        runner.evolve_forward(steps);
        runner.evolve_backward(steps);
        runner.phase_space_hamming_distance(&initial)
    }

    #[pyfunction]
    fn py_elementary_bits_erased(rule: u8, n_cells: usize) -> f64 {
        audit_elementary_ring_landauer(rule, n_cells, DEFAULT_TEMPERATURE_K).bits_erased_per_step
    }

    #[pymodule]
    fn finitum_automata(module: &Bound<'_, PyModule>) -> PyResult<()> {
        module.add_function(wrap_pyfunction!(py_rule30_center_column, module)?)?;
        module.add_function(wrap_pyfunction!(py_reversible_roundtrip_errors, module)?)?;
        module.add_function(wrap_pyfunction!(py_elementary_bits_erased, module)?)?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use crate::elementary::{step_elementary, BitRow};
    use crate::{sha256_hex, HppGas, RULE_184};

    #[test]
    fn rule_184_traffic_automaton_strictly_conserves_particle_number() {
        let mut curr = BitRow::deterministic_chaotic(1024, 0x7777_8888_9999_aaaa);
        let mut next = BitRow::zeros(1024);
        let initial_particles = curr.count_ones();

        for _ in 0..500 {
            step_elementary(RULE_184, &curr, &mut next);
            std::mem::swap(&mut curr, &mut next);
            assert_eq!(curr.count_ones(), initial_particles);
        }
    }

    #[test]
    fn hpp_density_wave_slab_propagates_symmetrically_into_vacuum_and_reverses() {
        let (width, height) = (128, 64);
        let initial = HppGas::density_wave_slab(width, height, 0x4242_1337);
        let total = initial.total_particles();
        let initial_cols = initial.column_particle_counts();
        assert_eq!(initial_cols[..32].iter().sum::<usize>(), 0);
        assert_eq!(initial_cols[96..].iter().sum::<usize>(), 0);

        let mut gas = initial.clone();
        gas.evolve_forward(32);
        assert_eq!(gas.total_particles(), total);

        let evolved_cols = gas.column_particle_counts();
        let left_wing: usize = evolved_cols[..32].iter().sum();
        let right_wing: usize = evolved_cols[96..].iter().sum();
        assert!(
            left_wing > 100,
            "left acoustic wave should reach outer columns, got {left_wing}"
        );
        assert!(
            right_wing > 100,
            "right acoustic wave should reach outer columns, got {right_wing}"
        );

        gas.evolve_backward(32);
        assert_eq!(gas.hamming_distance(&initial), 0);
    }

    #[test]
    fn canonical_serde_json_value_sorting_produces_deterministic_sha256() {
        let v1 = serde_json::json!({ "zeta": 2, "alpha": [1, 2, 3] });
        let v2 = serde_json::json!({ "alpha": [1, 2, 3], "zeta": 2 });
        let s1 = serde_json::to_string(&v1).expect("serialize v1");
        let s2 = serde_json::to_string(&v2).expect("serialize v2");
        assert_eq!(s1, r#"{"alpha":[1,2,3],"zeta":2}"#);
        assert_eq!(sha256_hex(s1.as_bytes()), sha256_hex(s2.as_bytes()));
    }
}
