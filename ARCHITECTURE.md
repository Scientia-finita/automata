# Architecture (`Scientia-finita/automata`)

## Overview

`finitum-automata` implements bit-packed 1D and 2D cellular automata and exact finitary statistical-mechanics experiments in safe Rust (`unsafe_code = "forbid"`). Every lattice transition operates strictly on integer `u64` bitboards (`0` floating-point operations inside state evolution), guaranteeing machine-independent determinism across `x86_64`, `aarch64`, and `wasm32`.

## Module Hierarchy

```text
src/sha256.rs                   (Dependency-free FIPS 180-4 SHA-256 for canonical JSON provenance)
src/elementary.rs               (64-cell/u64 SWAR elementary rules, OEIS A051023, causal light-cones)
        │
        ▼
src/reversible/
  ├── mod.rs                    (16-state Margolus LUTs, `MargolusRule`, 1D `SecondOrderAutomaton`)
  └── lattice_gas.rs            (2D periodic torus `HppGas` & `Critters` 64-bit SWAR row-pair engine)
        │
        ▼
src/thermodynamics/
  ├── mod.rs                    (Exact `binomial_u64`, Boltzmann/Shannon macro-entropy, Loschmidt runs)
  └── landauer.rs               (Exhaustive `2^K` microstate collision tables & `k_B T ln 2` heat)
        │
        ▼
src/lib.rs                      (Public Rust API + optional `--features python` PyO3 `abi3-py313` module)
src/bin/finitum_automata_bench.rs (Reproducible benchmark runner emitting SHA-256 JSON artifacts)
```

## Key Invariants

1. **Zero `unsafe` code:** `[lints.rust] unsafe_code = "forbid"` and `clippy::all = "deny"` are enforced at the Cargo manifest level.
2. **SWAR-to-scalar bit equivalence:** `HppGas::step_forward` and `step_backward` pack 32 `2x2` Margolus blocks per pair of `u64` row words using `EVEN_BITS = 0x5555_5555_5555_5555` masks and circular 1-bit row shifts for odd partitions, verified bit-for-bit against `step_scalar_reference` across even grid dimensions.
3. **Exact combinatorial multiplicity:** Macrocells contain at most $8 \times 8 = 64$ sites so $\binom{64}{n} < 2^{61}$ evaluates exactly in integer arithmetic before taking $\log_2$, avoiding Stirling approximations.
4. **Cross-Suite Provenance (`v1.2.0`):** `src/sha256.rs` hashes canonical key-sorted `serde_json::Value` payloads identically to `finitum_core.sha256_json` in `Scientia-finita/physics` and `Scientia-finita/gate`, and feeds directly into `vericore-automata` (`vericore v1.2.0`) and `Scientia-finita.github.io` (`public/artifacts/automata_thermodynamics.json`).
