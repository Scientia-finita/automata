//! Finitary statistical mechanics: coarse-grained Boltzmann/Shannon entropy, constructive
//! resolution of Loschmidt's paradox, and Landauer bit-erasure accounting on finite rings.

use serde::{Deserialize, Serialize};

use crate::elementary::{eval_elementary_minterms, BitRow};
use crate::reversible::{HppGas, MargolusRule, SecondOrderAutomaton};

/// Exact SI 2019 defining value of the Boltzmann constant (`k_B`) in Joules per Kelvin.
pub const BOLTZMANN_CONSTANT_J_PER_K: f64 = 1.380_649e-23;

/// Standard reference temperature (`300 K`) for Landauer heat dissipation accounting.
pub const DEFAULT_TEMPERATURE_K: f64 = 300.0;

/// Minimum thermodynamic heat (`k_B * T * ln(2)`, in Joules) dissipated per irreversibly erased bit.
#[inline]
pub fn landauer_joules_per_bit(temperature_k: f64) -> f64 {
    BOLTZMANN_CONSTANT_J_PER_K * temperature_k * std::f64::consts::LN_2
}

/// Binary Shannon entropy `h_2(p) = -p * log2(p) - (1 - p) * log2(1 - p)` in bits, with `h_2(0) = h_2(1) = 0`.
#[inline]
pub fn binary_entropy_bits(probability: f64) -> f64 {
    if probability <= 0.0 || probability >= 1.0 {
        return 0.0;
    }
    let q = 1.0 - probability;
    -(probability * probability.log2() + q * q.log2())
}

/// Exact integer binomial coefficient $\binom{n}{k}$ for $0 \le n \le 64$.
///
/// Even the central value $\binom{64}{32} = 1{,}832{,}624{,}140{,}942{,}590{,}534 < 2^{61}$ fits
/// without overflow in `u64`, enabling exact combinatorial Boltzmann multiplicity without
/// continuum Stirling approximations.
///
/// # Panics
///
/// Panics if `n > 64`.
pub fn binomial_u64(n: usize, k: usize) -> u64 {
    assert!(n <= 64, "binomial_u64 requires n <= 64, got {n}");
    if k > n {
        return 0;
    }
    let sym_k = k.min(n - k);
    let mut acc = 1u128;
    for idx in 0..sym_k {
        acc = (acc * ((n - idx) as u128)) / ((idx + 1) as u128);
    }
    u64::try_from(acc).expect("binomial(n <= 64, k) fits in u64")
}

/// Coarse-grained entropy summary across a partition of $M$ macrocells of $B$ sites each.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct CoarseEntropyMetrics {
    pub num_macrocells: usize,
    pub sites_per_macrocell: usize,
    pub shannon_bits_per_macrocell: f64,
    pub shannon_bits_per_site: f64,
    pub boltzmann_bits_per_macrocell: f64,
    pub total_coarse_shannon_bits: f64,
    pub total_coarse_boltzmann_bits: f64,
}

/// Computes coarse-grained block-Shannon and exact combinatorial Boltzmann entropies from
/// macrocell occupancy counts `counts`, where each macrocell contains `sites_per_macrocell` sites.
///
/// # Panics
///
/// Panics if `counts` is empty, `sites_per_macrocell == 0`, `sites_per_macrocell > 64`,
/// or any count exceeds `sites_per_macrocell`.
pub fn coarse_entropy_from_counts(
    counts: &[usize],
    sites_per_macrocell: usize,
) -> CoarseEntropyMetrics {
    assert!(!counts.is_empty(), "counts must be non-empty");
    assert!(
        (1..=64).contains(&sites_per_macrocell),
        "sites_per_macrocell ({sites_per_macrocell}) must be in 1..=64"
    );

    let b_f64 = sites_per_macrocell as f64;
    let m_f64 = counts.len() as f64;
    let mut sum_shannon_macro = 0.0_f64;
    let mut sum_boltzmann_macro = 0.0_f64;

    for &count in counts {
        assert!(
            count <= sites_per_macrocell,
            "macrocell count ({count}) exceeds sites_per_macrocell ({sites_per_macrocell})"
        );
        let p = count as f64 / b_f64;
        sum_shannon_macro += b_f64 * binary_entropy_bits(p);
        let multiplicity = binomial_u64(sites_per_macrocell, count);
        sum_boltzmann_macro += (multiplicity as f64).log2();
    }

    let shannon_bits_per_macrocell = sum_shannon_macro / m_f64;
    CoarseEntropyMetrics {
        num_macrocells: counts.len(),
        sites_per_macrocell,
        shannon_bits_per_macrocell,
        shannon_bits_per_site: shannon_bits_per_macrocell / b_f64,
        boltzmann_bits_per_macrocell: sum_boltzmann_macro / m_f64,
        total_coarse_shannon_bits: sum_shannon_macro,
        total_coarse_boltzmann_bits: sum_boltzmann_macro,
    }
}

/// Evaluates coarse-grained entropy of a 2D `HppGas` partitioned into `block_w x block_h` macrocells.
///
/// # Panics
///
/// Panics if `block_w * block_h > 64` or does not evenly tile `gas`.
pub fn gas_coarse_entropy(gas: &HppGas, block_w: usize, block_h: usize) -> CoarseEntropyMetrics {
    let counts = gas.macrocell_particle_counts(block_w, block_h);
    coarse_entropy_from_counts(&counts, block_w * block_h)
}

/// Evaluates coarse-grained entropy of a 1D `BitRow` partitioned into `block_sites`-cell blocks.
///
/// # Panics
///
/// Panics if `block_sites == 0`, `block_sites > 64`, or `row.num_cells() % block_sites != 0`.
pub fn bitrow_coarse_entropy(row: &BitRow, block_sites: usize) -> CoarseEntropyMetrics {
    assert!(
        block_sites > 0 && block_sites <= 64 && row.num_cells().is_multiple_of(block_sites),
        "row length ({}) must be divisible by block_sites ({block_sites} <= 64)",
        row.num_cells()
    );
    if block_sites == 64 {
        let counts: Vec<usize> = row
            .words()
            .iter()
            .copied()
            .map(|w| w.count_ones() as usize)
            .collect();
        return coarse_entropy_from_counts(&counts, 64);
    }

    let num_blocks = row.num_cells() / block_sites;
    let mut counts = vec![0usize; num_blocks];
    for idx in 0..row.num_cells() {
        if row.get(idx) {
            counts[idx / block_sites] += 1;
        }
    }
    coarse_entropy_from_counts(&counts, block_sites)
}

/// Single-step diagnostic point along a reversible macroscopic expansion trajectory.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct EntropyTrajectoryPoint {
    pub step: usize,
    pub shannon_bits_per_macrocell: f64,
    pub boltzmann_bits_per_macrocell: f64,
    pub left_chamber_particles: usize,
    pub right_chamber_particles: usize,
    pub total_particles: usize,
    pub micro_information_lost_bits: f64,
}

/// Complete outcome of the 2D Margolus lattice-gas Loschmidt paradox experiment.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct LoschmidtChamberReport {
    pub width: usize,
    pub height: usize,
    pub macrocell_width: usize,
    pub macrocell_height: usize,
    pub forward_steps: usize,
    pub total_particles: usize,
    pub initial_shannon_bits_per_macrocell: f64,
    pub equilibrium_shannon_bits_per_macrocell: f64,
    pub initial_boltzmann_bits_per_macrocell: f64,
    pub equilibrium_boltzmann_bits_per_macrocell: f64,
    pub micro_information_lost_bits: f64,
    pub unperturbed_reversal_hamming_error: usize,
    pub unperturbed_final_shannon_bits_per_macrocell: f64,
    pub unperturbed_vacuum_chamber_particles: usize,
    pub perturbed_reversal_hamming_divergence: usize,
    pub perturbed_final_shannon_bits_per_macrocell: f64,
    pub perturbed_vacuum_chamber_particles: usize,
    pub trajectory: Vec<EntropyTrajectoryPoint>,
}

/// Constructively resolves Loschmidt's paradox on a 2D `HppGas` torus (`width x height`)
/// partitioned into `8 x 8` (`64`-site) macrocells:
///
/// 1. Starts with all particles confined to the left chamber (`x < width / 2`) and pure vacuum
///    in `x >= width / 2`.
/// 2. Evolves `forward_steps` forward, verifying at every sample that `step_backward(step_forward)`
///    loses `0.0` microscopic bits while `S_coarse(t)` rises to macroscopic equilibrium.
/// 3. Compares exact time-reversal (`0` bit errors, returning all gas to the left chamber)
///    against time-reversal after a single 1-bit defect at `t = forward_steps`, quantifying
///    collision-cascade sensitivity and anti-thermodynamic instability.
///
/// # Panics
///
/// Panics if `width` or `height` is not a multiple of `8`, `width < 16`, or `sample_stride == 0`.
pub fn loschmidt_chamber_experiment(
    width: usize,
    height: usize,
    forward_steps: usize,
    sample_stride: usize,
    seed: u64,
) -> LoschmidtChamberReport {
    assert!(
        width >= 16 && width.is_multiple_of(8) && height >= 8 && height.is_multiple_of(8),
        "width ({width}) and height ({height}) must be multiples of 8 (width >= 16)"
    );
    assert!(sample_stride >= 1, "sample_stride must be >= 1");

    let (block_w, block_h) = (8, 8);
    let initial = HppGas::chamber_expansion(width, height, seed);
    let total_particles = initial.total_particles();
    let init_entropy = gas_coarse_entropy(&initial, block_w, block_h);

    let mut gas = initial.clone();
    let mut trajectory = Vec::new();
    let mut micro_lost_bits = 0.0_f64;

    trajectory.push(EntropyTrajectoryPoint {
        step: 0,
        shannon_bits_per_macrocell: init_entropy.shannon_bits_per_macrocell,
        boltzmann_bits_per_macrocell: init_entropy.boltzmann_bits_per_macrocell,
        left_chamber_particles: total_particles,
        right_chamber_particles: 0,
        total_particles,
        micro_information_lost_bits: 0.0,
    });

    for step in 1..=forward_steps {
        let prev_snapshot = if step.is_multiple_of(sample_stride) || step == forward_steps {
            Some(gas.clone())
        } else {
            None
        };

        gas.step_forward();
        assert_eq!(gas.total_particles(), total_particles);

        if let Some(prev_state) = prev_snapshot {
            let mut probe = gas.clone();
            probe.step_backward();
            let step_err = probe.hamming_distance(&prev_state) as f64;
            micro_lost_bits = micro_lost_bits.max(step_err);

            let ent = gas_coarse_entropy(&gas, block_w, block_h);
            let right_p = gas.region_particles((width / 2)..width, 0..height);
            let left_p = total_particles - right_p;
            trajectory.push(EntropyTrajectoryPoint {
                step,
                shannon_bits_per_macrocell: ent.shannon_bits_per_macrocell,
                boltzmann_bits_per_macrocell: ent.boltzmann_bits_per_macrocell,
                left_chamber_particles: left_p,
                right_chamber_particles: right_p,
                total_particles,
                micro_information_lost_bits: step_err,
            });
        }
    }

    let eq_entropy = gas_coarse_entropy(&gas, block_w, block_h);

    let mut unperturbed = gas.clone();
    unperturbed.evolve_backward(forward_steps);
    let unperturbed_err = unperturbed.hamming_distance(&initial);
    let unperturbed_ent = gas_coarse_entropy(&unperturbed, block_w, block_h);
    let unperturbed_vac = unperturbed.region_particles((width / 2)..width, 0..height);

    if unperturbed_err > 0 {
        micro_lost_bits = micro_lost_bits.max(unperturbed_err as f64);
    }

    let mut perturbed = gas;
    perturbed.flip(width / 2, height / 2);
    perturbed.evolve_backward(forward_steps);
    let perturbed_div = perturbed.hamming_distance(&initial);
    let perturbed_ent = gas_coarse_entropy(&perturbed, block_w, block_h);
    let perturbed_vac = perturbed.region_particles((width / 2)..width, 0..height);

    LoschmidtChamberReport {
        width,
        height,
        macrocell_width: block_w,
        macrocell_height: block_h,
        forward_steps,
        total_particles,
        initial_shannon_bits_per_macrocell: init_entropy.shannon_bits_per_macrocell,
        equilibrium_shannon_bits_per_macrocell: eq_entropy.shannon_bits_per_macrocell,
        initial_boltzmann_bits_per_macrocell: init_entropy.boltzmann_bits_per_macrocell,
        equilibrium_boltzmann_bits_per_macrocell: eq_entropy.boltzmann_bits_per_macrocell,
        micro_information_lost_bits: micro_lost_bits,
        unperturbed_reversal_hamming_error: unperturbed_err,
        unperturbed_final_shannon_bits_per_macrocell: unperturbed_ent.shannon_bits_per_macrocell,
        unperturbed_vacuum_chamber_particles: unperturbed_vac,
        perturbed_reversal_hamming_divergence: perturbed_div,
        perturbed_final_shannon_bits_per_macrocell: perturbed_ent.shannon_bits_per_macrocell,
        perturbed_vacuum_chamber_particles: perturbed_vac,
        trajectory,
    }
}

/// Sensitivity report for 1D second-order reversible chaotic evolution with/without a 1-bit flip.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Loschmidt1DReport {
    pub rule: u8,
    pub num_cells: usize,
    pub forward_steps: usize,
    pub initial_shannon_bits_per_macrocell: f64,
    pub chaotic_shannon_bits_per_macrocell: f64,
    pub unperturbed_reversal_hamming_error: usize,
    pub unperturbed_final_shannon_bits_per_macrocell: f64,
    pub perturbed_reversal_hamming_divergence: usize,
    pub perturbed_final_shannon_bits_per_macrocell: f64,
    pub empirical_lyapunov_bits_growth_per_step: f64,
}

/// Evolves a structured low-entropy 1D second-order reversible automaton into high-entropy chaos
/// and compares exact time-reversal (`0` bit errors) against a 1-bit perturbed time-reversal.
///
/// # Panics
///
/// Panics if `num_cells < 64` or `num_cells % 64 != 0` or `forward_steps == 0`.
pub fn loschmidt_1d_experiment(
    rule: u8,
    num_cells: usize,
    forward_steps: usize,
) -> Loschmidt1DReport {
    assert!(
        num_cells >= 64 && num_cells.is_multiple_of(64),
        "num_cells ({num_cells}) must be a multiple of 64"
    );
    assert!(forward_steps >= 1, "forward_steps must be >= 1");

    let initial = SecondOrderAutomaton::new(
        rule,
        BitRow::structured_low_entropy(num_cells),
        BitRow::zeros(num_cells),
    );
    let init_ent = bitrow_coarse_entropy(initial.curr(), 64);

    let mut evolved = initial.clone();
    evolved.evolve_forward(forward_steps);
    let chaotic_ent = bitrow_coarse_entropy(evolved.curr(), 64);

    let mut unperturbed = evolved.clone();
    unperturbed.evolve_backward(forward_steps);
    let unperturbed_err = unperturbed.phase_space_hamming_distance(&initial);
    let unperturbed_ent = bitrow_coarse_entropy(unperturbed.curr(), 64);

    let mut perturbed = evolved;
    perturbed.curr_mut().flip(0);
    perturbed.evolve_backward(forward_steps);
    let perturbed_div = perturbed.phase_space_hamming_distance(&initial);
    let perturbed_ent = bitrow_coarse_entropy(perturbed.curr(), 64);

    let lyapunov_rate = if perturbed_div > 1 {
        (perturbed_div as f64).log2() / (forward_steps as f64)
    } else {
        0.0
    };

    Loschmidt1DReport {
        rule,
        num_cells,
        forward_steps,
        initial_shannon_bits_per_macrocell: init_ent.shannon_bits_per_macrocell,
        chaotic_shannon_bits_per_macrocell: chaotic_ent.shannon_bits_per_macrocell,
        unperturbed_reversal_hamming_error: unperturbed_err,
        unperturbed_final_shannon_bits_per_macrocell: unperturbed_ent.shannon_bits_per_macrocell,
        perturbed_reversal_hamming_divergence: perturbed_div,
        perturbed_final_shannon_bits_per_macrocell: perturbed_ent.shannon_bits_per_macrocell,
        empirical_lyapunov_bits_growth_per_step: lyapunov_rate,
    }
}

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
        audit_second_order_ring_landauer, binomial_u64, loschmidt_1d_experiment,
        loschmidt_chamber_experiment, step_elementary_ring_u64, DEFAULT_TEMPERATURE_K,
    };
    use crate::elementary::{step_elementary, BitRow, RULE_110, RULE_30, RULE_90};
    use crate::reversible::MargolusRule;

    #[test]
    fn exact_binomial_64_32_matches_known_integer_value() {
        assert_eq!(binomial_u64(64, 0), 1);
        assert_eq!(binomial_u64(64, 1), 64);
        assert_eq!(binomial_u64(64, 32), 1_832_624_140_942_590_534);
        assert_eq!(binomial_u64(64, 64), 1);
    }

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
    fn loschmidt_chamber_rises_monotonically_during_expansion_and_reverses_until_perturbed() {
        let report = loschmidt_chamber_experiment(128, 128, 20, 4, 0x2026_f191_7001);

        assert_eq!(report.micro_information_lost_bits, 0.0);
        assert_eq!(report.unperturbed_reversal_hamming_error, 0);
        assert_eq!(report.unperturbed_vacuum_chamber_particles, 0);
        assert!(
            (report.unperturbed_final_shannon_bits_per_macrocell
                - report.initial_shannon_bits_per_macrocell)
                .abs()
                < 1e-12
        );

        assert!(
            report.equilibrium_shannon_bits_per_macrocell
                > report.initial_shannon_bits_per_macrocell + 17.0
        );
        assert!(
            report.equilibrium_boltzmann_bits_per_macrocell
                > report.initial_boltzmann_bits_per_macrocell + 16.0
        );

        for window in report.trajectory.windows(2) {
            assert!(
                window[1].shannon_bits_per_macrocell > window[0].shannon_bits_per_macrocell,
                "coarse-grained entropy must strictly rise during chamber expansion into vacuum: {} -> {}",
                window[0].shannon_bits_per_macrocell,
                window[1].shannon_bits_per_macrocell
            );
        }

        assert!(report.perturbed_reversal_hamming_divergence > 20);
        assert!(report.perturbed_vacuum_chamber_particles > 0);
        assert!(
            report.perturbed_final_shannon_bits_per_macrocell
                > report.initial_shannon_bits_per_macrocell
        );
    }

    #[test]
    fn loschmidt_1d_rule30r_shows_positive_lyapunov_divergence_under_1bit_defect() {
        let rep = loschmidt_1d_experiment(RULE_30, 4096, 5000);
        assert_eq!(rep.unperturbed_reversal_hamming_error, 0);
        assert!(
            rep.chaotic_shannon_bits_per_macrocell > rep.initial_shannon_bits_per_macrocell + 45.0
        );
        assert!(rep.perturbed_reversal_hamming_divergence > 1000);
        assert!(
            rep.perturbed_final_shannon_bits_per_macrocell
                > rep.initial_shannon_bits_per_macrocell + 20.0
        );
        assert!(rep.empirical_lyapunov_bits_growth_per_step > 0.002);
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
