// Copyright 2026 Zuhal Karadavut
// SPDX-License-Identifier: Apache-2.0

//! Hardware benchmark and finitary thermodynamics artifact generator for `finitum-automata`.

use std::fs;
use std::hint::black_box;
use std::path::PathBuf;
use std::process::Command;
use std::time::Instant;

use finitum_automata::{
    bitrow_coarse_entropy, loschmidt_1d_experiment, loschmidt_chamber_experiment,
    perturbation_cone, rule30_center_column, sha256_hex, standard_landauer_comparison_table,
    step_elementary, step_elementary_scalar, BitRow, HppGas, SecondOrderAutomaton,
    BOLTZMANN_CONSTANT_J_PER_K, DEFAULT_TEMPERATURE_K, RULE_110, RULE_30,
};
use serde::Serialize;

#[inline]
fn round6(val: f64) -> f64 {
    (val * 1_000_000.0).round() / 1_000_000.0
}

fn detect_cpu_model() -> String {
    if cfg!(target_os = "windows") {
        if let Ok(output) = Command::new("reg")
            .args([
                "query",
                r"HKLM\HARDWARE\DESCRIPTION\System\CentralProcessor\0",
                "/v",
                "ProcessorNameString",
            ])
            .output()
        {
            let text = String::from_utf8_lossy(&output.stdout);
            for line in text.lines() {
                if let Some(idx) = line.find("REG_SZ") {
                    let model = line[idx + "REG_SZ".len()..].trim();
                    if !model.is_empty() {
                        return model.to_owned();
                    }
                }
            }
        }
    }
    std::env::var("PROCESSOR_IDENTIFIER").unwrap_or_else(|_| std::env::consts::ARCH.to_owned())
}

fn detect_rustc_version() -> String {
    if let Ok(output) = Command::new("rustc").arg("--version").output() {
        let text = String::from_utf8_lossy(&output.stdout).trim().to_owned();
        if !text.is_empty() {
            return text;
        }
    }
    "rustc (unknown)".to_owned()
}

#[derive(Serialize)]
struct LeanCertificateRef {
    module: &'static str,
    theorem: &'static str,
    uses_classical_choice: bool,
}

#[derive(Serialize)]
struct ArtifactProvenance {
    schema_version: &'static str,
    generator: &'static str,
    hardware_tier: &'static str,
    lean_certificates: Vec<LeanCertificateRef>,
    payload_sha256: String,
}

#[derive(Serialize)]
struct HardwareMetadata {
    cpu_model: String,
    logical_cores: usize,
    os: &'static str,
    arch: &'static str,
    rustc_version: String,
    crate_version: &'static str,
    word_bits: usize,
    unsafe_code_policy: &'static str,
}

#[derive(Serialize)]
struct ElementaryThroughputMetrics {
    num_cells: usize,
    swar_words: usize,
    swar_steps: usize,
    scalar_steps: usize,
    rule30_swar_elapsed_ms: f64,
    rule30_swar_gcells_per_sec: f64,
    general_minterm_rule73_elapsed_ms: f64,
    general_minterm_rule73_gcells_per_sec: f64,
    rule30_scalar_elapsed_ms: f64,
    rule30_scalar_gcells_per_sec: f64,
    swar_speedup_over_scalar: f64,
    rule30_oeis_a051023_first_20: Vec<u8>,
}

#[derive(Serialize)]
struct LightConeMetrics {
    rule: u8,
    num_cells: usize,
    steps: usize,
    elapsed_ms: f64,
    light_cone_violations: usize,
    max_left_speed_cells_per_step: f64,
    max_right_speed_cells_per_step: f64,
    final_left_speed_cells_per_step: f64,
    final_right_speed_cells_per_step: f64,
    final_hamming_divergence: usize,
}

#[derive(Serialize)]
struct Reversible1DMetrics {
    rule: u8,
    num_cells: usize,
    phase_space_bits: usize,
    forward_steps: usize,
    backward_steps: usize,
    elapsed_ms: f64,
    throughput_gcells_per_sec: f64,
    initial_shannon_bits_per_macrocell: f64,
    peak_chaos_shannon_bits_per_macrocell: f64,
    peak_chaos_phase_hamming_from_initial: usize,
    roundtrip_hamming_bit_errors: usize,
    perturbed_1bit_reversal_hamming_divergence: usize,
    perturbed_1bit_final_shannon_bits_per_macrocell: f64,
    empirical_lyapunov_bits_growth_per_step: f64,
}

#[derive(Serialize)]
struct TrajectorySampleOut {
    step: usize,
    shannon_bits_per_macrocell: f64,
    boltzmann_bits_per_macrocell: f64,
    left_chamber_particles: usize,
    right_chamber_particles: usize,
    total_particles: usize,
    micro_information_lost_bits: f64,
}

#[derive(Serialize)]
struct Margolus2DMetrics {
    torus_width: usize,
    torus_height: usize,
    macrocell_shape: [usize; 2],
    forward_steps: usize,
    loschmidt_experiment_elapsed_ms: f64,
    pure_kernel_256x256_steps: usize,
    pure_kernel_elapsed_ms: f64,
    pure_kernel_gsites_per_sec: f64,
    total_particles_conserved: usize,
    initial_shannon_bits_per_macrocell: f64,
    equilibrium_shannon_bits_per_macrocell: f64,
    initial_boltzmann_bits_per_macrocell: f64,
    equilibrium_boltzmann_bits_per_macrocell: f64,
    micro_information_lost_bits: f64,
    unperturbed_reversal_hamming_error: usize,
    unperturbed_final_shannon_bits_per_macrocell: f64,
    unperturbed_vacuum_chamber_particles: usize,
    perturbed_1bit_reversal_hamming_divergence: usize,
    perturbed_1bit_final_shannon_bits_per_macrocell: f64,
    perturbed_1bit_vacuum_chamber_particles: usize,
    density_wave_slab_outer_wing_particles_after_32_steps: usize,
    entropy_trajectory: Vec<TrajectorySampleOut>,
}

#[derive(Serialize)]
struct LandauerRowOut {
    system_name: String,
    state_bits: usize,
    total_states: usize,
    image_states: usize,
    in_degree_collisions: usize,
    max_in_degree: usize,
    is_bijective: bool,
    initial_ensemble_shannon_bits: f64,
    post_step_ensemble_shannon_bits: f64,
    bits_erased_per_step: f64,
    landauer_min_zeptojoules_per_step_at_300k: f64,
}

#[derive(Serialize)]
struct LandauerSectionOut {
    temperature_k: f64,
    boltzmann_constant_j_per_k: f64,
    zeptojoules_per_bit_at_300k: f64,
    audit_elapsed_ms: f64,
    systems: Vec<LandauerRowOut>,
}

fn bench_elementary_throughput() -> ElementaryThroughputMetrics {
    let num_cells = 65_536;
    let swar_steps = 20_000;
    let scalar_steps = 400;

    let seed_row = BitRow::deterministic_chaotic(num_cells, 0x2026_1201_f191_7000);
    let mut curr = seed_row.clone();
    let mut next = BitRow::zeros(num_cells);

    for _ in 0..200 {
        step_elementary(RULE_30, &curr, &mut next);
        std::mem::swap(&mut curr, &mut next);
    }

    let t_swar30 = Instant::now();
    for _ in 0..swar_steps {
        step_elementary(RULE_30, black_box(&curr), &mut next);
        std::mem::swap(&mut curr, &mut next);
    }
    black_box(&curr);
    let swar30_sec = t_swar30.elapsed().as_secs_f64();

    let mut m_curr = seed_row.clone();
    let mut m_next = BitRow::zeros(num_cells);
    let t_minterm = Instant::now();
    for _ in 0..swar_steps {
        step_elementary(73, black_box(&m_curr), &mut m_next);
        std::mem::swap(&mut m_curr, &mut m_next);
    }
    black_box(&m_curr);
    let minterm_sec = t_minterm.elapsed().as_secs_f64();

    let mut s_curr = seed_row;
    let mut s_next = BitRow::zeros(num_cells);
    let t_scalar = Instant::now();
    for _ in 0..scalar_steps {
        step_elementary_scalar(RULE_30, black_box(&s_curr), &mut s_next);
        std::mem::swap(&mut s_curr, &mut s_next);
    }
    black_box(&s_curr);
    let scalar_sec = t_scalar.elapsed().as_secs_f64();

    let swar30_gcells = ((num_cells as f64) * (swar_steps as f64)) / (swar30_sec * 1.0e9);
    let minterm_gcells = ((num_cells as f64) * (swar_steps as f64)) / (minterm_sec * 1.0e9);
    let scalar_gcells = ((num_cells as f64) * (scalar_steps as f64)) / (scalar_sec * 1.0e9);

    ElementaryThroughputMetrics {
        num_cells,
        swar_words: num_cells / 64,
        swar_steps,
        scalar_steps,
        rule30_swar_elapsed_ms: round6(swar30_sec * 1000.0),
        rule30_swar_gcells_per_sec: round6(swar30_gcells),
        general_minterm_rule73_elapsed_ms: round6(minterm_sec * 1000.0),
        general_minterm_rule73_gcells_per_sec: round6(minterm_gcells),
        rule30_scalar_elapsed_ms: round6(scalar_sec * 1000.0),
        rule30_scalar_gcells_per_sec: round6(scalar_gcells),
        swar_speedup_over_scalar: round6(swar30_gcells / scalar_gcells),
        rule30_oeis_a051023_first_20: rule30_center_column(20),
    }
}

fn bench_light_cones() -> Vec<LightConeMetrics> {
    let num_cells = 8_192;
    let steps = 2_048;
    let background = BitRow::deterministic_chaotic(num_cells, 0x517c_c1b7_2722_0a95);

    [RULE_30, RULE_110]
        .into_iter()
        .map(|rule| {
            let t0 = Instant::now();
            let rep = perturbation_cone(rule, &background, num_cells / 2, steps, 512);
            let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;
            assert_eq!(rep.light_cone_violations, 0);
            LightConeMetrics {
                rule,
                num_cells,
                steps,
                elapsed_ms: round6(elapsed_ms),
                light_cone_violations: rep.light_cone_violations,
                max_left_speed_cells_per_step: round6(rep.max_left_speed),
                max_right_speed_cells_per_step: round6(rep.max_right_speed),
                final_left_speed_cells_per_step: round6(rep.final_left_speed),
                final_right_speed_cells_per_step: round6(rep.final_right_speed),
                final_hamming_divergence: rep.final_hamming_divergence,
            }
        })
        .collect()
}

fn bench_reversible_1d() -> Reversible1DMetrics {
    let num_cells = 4_096;
    let steps = 10_000;

    let initial = SecondOrderAutomaton::new(
        RULE_30,
        BitRow::structured_low_entropy(num_cells),
        BitRow::single_seed(num_cells, 0),
    );
    let init_ent = bitrow_coarse_entropy(initial.curr(), 64);

    let mut runner = initial.clone();
    let t0 = Instant::now();
    runner.evolve_forward(steps);
    let mid_ent = bitrow_coarse_entropy(runner.curr(), 64);
    let mid_hamming = runner.phase_space_hamming_distance(&initial);
    runner.evolve_backward(steps);
    let elapsed_sec = t0.elapsed().as_secs_f64();

    let roundtrip_errors = runner.phase_space_hamming_distance(&initial);
    assert_eq!(roundtrip_errors, 0);

    let sensitivity = loschmidt_1d_experiment(RULE_30, num_cells, 5_000);
    let total_cell_updates = (num_cells as f64) * ((2 * steps) as f64);

    Reversible1DMetrics {
        rule: RULE_30,
        num_cells,
        phase_space_bits: 2 * num_cells,
        forward_steps: steps,
        backward_steps: steps,
        elapsed_ms: round6(elapsed_sec * 1000.0),
        throughput_gcells_per_sec: round6(total_cell_updates / (elapsed_sec * 1.0e9)),
        initial_shannon_bits_per_macrocell: round6(init_ent.shannon_bits_per_macrocell),
        peak_chaos_shannon_bits_per_macrocell: round6(mid_ent.shannon_bits_per_macrocell),
        peak_chaos_phase_hamming_from_initial: mid_hamming,
        roundtrip_hamming_bit_errors: roundtrip_errors,
        perturbed_1bit_reversal_hamming_divergence: sensitivity
            .perturbed_reversal_hamming_divergence,
        perturbed_1bit_final_shannon_bits_per_macrocell: round6(
            sensitivity.perturbed_final_shannon_bits_per_macrocell,
        ),
        empirical_lyapunov_bits_growth_per_step: round6(
            sensitivity.empirical_lyapunov_bits_growth_per_step,
        ),
    }
}

fn bench_margolus_2d() -> Margolus2DMetrics {
    let t_exp = Instant::now();
    let rep = loschmidt_chamber_experiment(256, 128, 48, 6, 0x2026_f191_7002);
    let exp_ms = t_exp.elapsed().as_secs_f64() * 1000.0;

    assert_eq!(rep.unperturbed_reversal_hamming_error, 0);
    assert_eq!(rep.micro_information_lost_bits, 0.0);

    let kernel_steps = 2_000;
    let mut perf_gas = HppGas::chamber_expansion(256, 256, 0x99aa_bbcc_ddee_ff00);
    for _ in 0..50 {
        perf_gas.step_forward();
    }
    let t_kern = Instant::now();
    for _ in 0..kernel_steps {
        perf_gas.step_forward();
    }
    black_box(&perf_gas);
    let kern_sec = t_kern.elapsed().as_secs_f64();
    let gsites_per_sec = ((256.0 * 256.0) * (kernel_steps as f64)) / (kern_sec * 1.0e9);

    let mut wave_gas = HppGas::density_wave_slab(128, 64, 0x4242_1337);
    wave_gas.evolve_forward(32);
    let cols = wave_gas.column_particle_counts();
    let outer_wings = cols[..32].iter().sum::<usize>() + cols[96..].iter().sum::<usize>();

    let trajectory = rep
        .trajectory
        .into_iter()
        .map(|pt| TrajectorySampleOut {
            step: pt.step,
            shannon_bits_per_macrocell: round6(pt.shannon_bits_per_macrocell),
            boltzmann_bits_per_macrocell: round6(pt.boltzmann_bits_per_macrocell),
            left_chamber_particles: pt.left_chamber_particles,
            right_chamber_particles: pt.right_chamber_particles,
            total_particles: pt.total_particles,
            micro_information_lost_bits: round6(pt.micro_information_lost_bits),
        })
        .collect();

    Margolus2DMetrics {
        torus_width: rep.width,
        torus_height: rep.height,
        macrocell_shape: [rep.macrocell_width, rep.macrocell_height],
        forward_steps: rep.forward_steps,
        loschmidt_experiment_elapsed_ms: round6(exp_ms),
        pure_kernel_256x256_steps: kernel_steps,
        pure_kernel_elapsed_ms: round6(kern_sec * 1000.0),
        pure_kernel_gsites_per_sec: round6(gsites_per_sec),
        total_particles_conserved: rep.total_particles,
        initial_shannon_bits_per_macrocell: round6(rep.initial_shannon_bits_per_macrocell),
        equilibrium_shannon_bits_per_macrocell: round6(rep.equilibrium_shannon_bits_per_macrocell),
        initial_boltzmann_bits_per_macrocell: round6(rep.initial_boltzmann_bits_per_macrocell),
        equilibrium_boltzmann_bits_per_macrocell: round6(
            rep.equilibrium_boltzmann_bits_per_macrocell,
        ),
        micro_information_lost_bits: round6(rep.micro_information_lost_bits),
        unperturbed_reversal_hamming_error: rep.unperturbed_reversal_hamming_error,
        unperturbed_final_shannon_bits_per_macrocell: round6(
            rep.unperturbed_final_shannon_bits_per_macrocell,
        ),
        unperturbed_vacuum_chamber_particles: rep.unperturbed_vacuum_chamber_particles,
        perturbed_1bit_reversal_hamming_divergence: rep.perturbed_reversal_hamming_divergence,
        perturbed_1bit_final_shannon_bits_per_macrocell: round6(
            rep.perturbed_final_shannon_bits_per_macrocell,
        ),
        perturbed_1bit_vacuum_chamber_particles: rep.perturbed_vacuum_chamber_particles,
        density_wave_slab_outer_wing_particles_after_32_steps: outer_wings,
        entropy_trajectory: trajectory,
    }
}

fn bench_landauer_table() -> LandauerSectionOut {
    let t0 = Instant::now();
    let table = standard_landauer_comparison_table(16, DEFAULT_TEMPERATURE_K);
    let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;

    let zj_per_bit =
        BOLTZMANN_CONSTANT_J_PER_K * DEFAULT_TEMPERATURE_K * std::f64::consts::LN_2 * 1.0e21;

    let systems = table
        .into_iter()
        .map(|row| LandauerRowOut {
            system_name: row.system_name,
            state_bits: row.state_bits,
            total_states: row.total_states,
            image_states: row.image_states,
            in_degree_collisions: row.in_degree_collisions,
            max_in_degree: row.max_in_degree,
            is_bijective: row.is_bijective,
            initial_ensemble_shannon_bits: round6(row.initial_ensemble_shannon_bits),
            post_step_ensemble_shannon_bits: round6(row.post_step_ensemble_shannon_bits),
            bits_erased_per_step: round6(row.bits_erased_per_step),
            landauer_min_zeptojoules_per_step_at_300k: round6(
                row.landauer_min_zeptojoules_per_step,
            ),
        })
        .collect();

    LandauerSectionOut {
        temperature_k: DEFAULT_TEMPERATURE_K,
        boltzmann_constant_j_per_k: BOLTZMANN_CONSTANT_J_PER_K,
        zeptojoules_per_bit_at_300k: round6(zj_per_bit),
        audit_elapsed_ms: round6(elapsed_ms),
        systems,
    }
}

fn main() {
    let output_path = std::env::args().nth(1).map_or_else(
        || PathBuf::from("results/automata_thermodynamics.json"),
        PathBuf::from,
    );

    let hardware = HardwareMetadata {
        cpu_model: detect_cpu_model(),
        logical_cores: std::thread::available_parallelism().map_or(1, std::num::NonZero::get),
        os: std::env::consts::OS,
        arch: std::env::consts::ARCH,
        rustc_version: detect_rustc_version(),
        crate_version: env!("CARGO_PKG_VERSION"),
        word_bits: 64,
        unsafe_code_policy: "forbid",
    };

    let elementary = bench_elementary_throughput();
    let light_cones = bench_light_cones();
    let reversible_1d = bench_reversible_1d();
    let margolus_2d = bench_margolus_2d();
    let landauer = bench_landauer_table();

    let payload = serde_json::json!({
        "hardware": hardware,
        "elementary_swar_benchmark": elementary,
        "causal_light_cones": light_cones,
        "reversible_1d_10k_roundtrip": reversible_1d,
        "margolus_2d_loschmidt_expansion": margolus_2d,
        "landauer_bit_erasure_audit": landauer,
    });

    let canonical_payload =
        serde_json::to_string(&payload).expect("canonical JSON payload serialization");
    let payload_sha256 = sha256_hex(canonical_payload.as_bytes());

    let provenance = ArtifactProvenance {
        schema_version: "1.0",
        generator: "finitum_automata_bench",
        hardware_tier: "local-cpu-swar64",
        lean_certificates: vec![
            LeanCertificateRef {
                module: "Finitum.Automata",
                theorem: "elementary_light_cone_bound",
                uses_classical_choice: false,
            },
            LeanCertificateRef {
                module: "Finitum.Automata",
                theorem: "second_order_step_bijective",
                uses_classical_choice: false,
            },
            LeanCertificateRef {
                module: "Finitum.Thermodynamics",
                theorem: "bijective_zero_landauer_erasure",
                uses_classical_choice: false,
            },
        ],
        payload_sha256: payload_sha256.clone(),
    };

    let artifact = serde_json::json!({
        "provenance": provenance,
        "payload": payload,
    });

    if let Some(parent) = output_path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create parent directory for benchmark JSON");
        }
    }
    let mut pretty = serde_json::to_string_pretty(&artifact).expect("pretty JSON serialization");
    pretty.push('\n');
    fs::write(&output_path, pretty).expect("write benchmark JSON artifact");

    println!(
        "Wrote {} (payload_sha256 = {payload_sha256})",
        output_path.display()
    );
}
