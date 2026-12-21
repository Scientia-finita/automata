# automata: Reversible SWAR Lattice Gases & Finitary Thermodynamics

[![ci](https://github.com/Scientia-finita/automata/actions/workflows/ci.yml/badge.svg)](https://github.com/Scientia-finita/automata/actions/workflows/ci.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24733979.svg)](https://doi.org/10.5281/zenodo.24733979)

`Scientia-finita/automata` (`finitum-automata`) is a `#![forbid(unsafe_code)]` Rust engine packing 64 discrete lattice sites into each `u64` machine register to evaluate Wolfram elementary rules (`182.11 Gcells/s` on Rule 30), second-order reversible Fredkin automata (`94.96 Gcells/s` on `Rule 30R`), and zero-float 2D Toffoli-Margolus `HppGas` / `Critters` block lattice gases (`15.76 Gsites/s`). It demonstrates how coarse-grained Boltzmann entropy grows during chamber expansion (`29.94` to `46.49 bits/macrocell`) while microscopic bit loss remains identically `0.0` bits, and audits exact Landauer bit-erasure heat ($k_B T \ln 2$) across $2^{16} = 65,536$-state rings and tori.

- **Interactive 60 FPS WebGPU Chamber Lab:** [https://scientia-finita.github.io/#exp-1](https://scientia-finita.github.io/#exp-1)
- **Side-by-Side Reversible HPP Gas & Rule 30 Cone Lab (`physdeck v1.2.0`):** [https://zuhalsicimkaradavut.com/physdeck/#deck=automata-gas&seed=42](https://zuhalsicimkaradavut.com/physdeck/#deck=automata-gas&seed=42)
- **Companion Lean 4.36.0 Proofs:** [Scientia-finita/proofs](https://github.com/Scientia-finita/proofs) · **Author:** [Zuhal Karadavut](https://zuhalsicimkaradavut.com) · **License:** `Apache-2.0`

---

## Where Teams Use This & Connection to `vericore`, `invaria`, and `physdeck` (`v1.2.0`)

Simulation, formal-verification, and discrete-systems teams use `Scientia-finita/automata` as a bit-exact reference benchmark for causal light-cone propagation, microscopic reversibility, and SHA-256 provenance hashing without floating-point truncation drift. Within the unified `v1.2.0` verification triangle:

- **[`vericore` (`v1.2.0`)](https://github.com/zuhalsicim/vericore)** ([live WASM kernel](https://zuhalsicimkaradavut.com/vericore/)) embeds these 64-bit SWAR cellular automata, reversible 2D Margolus `HppGas` kernels, Landauer collision counters, and dependency-free FIPS 180-4 SHA-256 routines directly inside `vericore-automata`, paired with 106 exported `Finitum` Lean 4.36.0 theorems and a pointer-free C11/C++20 FFI header.
- **[`invaria` (`v1.2.0`)](https://github.com/zuhalsicim/invaria)** ([live Pyodide studio](https://zuhalsicimkaradavut.com/invaria/)) pairs discrete conservation, frame-contiguous SHA-256 replay (`audit_arc_replay`), and causal support checks with continuous Python/NumPy/Array-API physics gates, exporting `physdeck.trace.v1` envelopes whenever a candidate rollout loses microscopic invariants.
- **[`physdeck` (`v1.2.0`)](https://github.com/zuhalsicim/physdeck)** ([Deck 2](https://zuhalsicimkaradavut.com/physdeck/#deck=automata-gas&seed=42)) and **[`scientia-finita.github.io`](https://scientia-finita.github.io/)** execute the identical 16-state Margolus `HppGas` involution in WebGPU `.wgsl` compute shaders and bit-exact TypeScript fallback kernels at 60 FPS so anyone can inject a 1-bit perturbation before reversing time.

---

## Measured Results (`AMD Ryzen 7 5800HS`, `rustc 1.100.1`)

Every figure below is verified in [`results/automata_thermodynamics.json`](results/automata_thermodynamics.json) (`SHA-256: 3f7ede30de685ca2dd8b79bebd0bcc566f890663e28eb1d0797618459d58b545`).

| Experiment | Metric | Measured Value |
| :--- | :--- | ---: |
| **Rule 30 (`u64` SWAR vs scalar)** | Cell updates / second (`Speedup`) | **182.11 Gcells/s** (`1,016.9x`) |
| **Rule 30 Causal Light-Cone (`8,192` cells, `2,048` steps)** | Out-of-cone violations ($c > 1$) | **0 violations** |
| **General 256-Rule 8-Minterm SWAR** | Cell updates / second | **58.02 Gcells/s** |
| **1D Reversible `Rule 30R` (`10,000` steps out & back)** | Throughput / Round-trip bit errors | **94.96 Gcells/s** / **0 errors** |
| **1D Reversible `Rule 30R` + 1-Bit Defect** | Divergent phase-space bits after reversal | **4,065 bits** |
| **2D `HppGas` Chamber Expansion (`256 x 128`, `0` floats)** | Kernel throughput / Conserved particles / Vacuum fill | **15.76 Gsites/s** / **8,258** / **3,853 particles** |
| **2D `HppGas` Coarse Boltzmann Entropy (`8 x 8` macrocells)** | Initial bottle -> Expanded room (`48` steps) | **29.94 -> 46.49 bits/macrocell** |
| **2D `HppGas` Exact Time Reversal vs 1-Bit Flip** | Stranded vacuum particles (`Exact` / `1-bit flip`) | **0 particles** / **49 particles** (`3,147` bits) |
| **16-Bit Landauer Audit (`65,536` states at `300 K`)** | Heat erased: `HppGas` & `30R` vs `Rule 30` vs `Rule 90` | **0.0 zJ** vs **0.205 zJ** (`0.0713` b) vs **5.742 zJ** (`2.0` b) |

---

## How It Compares to Existing Lattice-Gas & CA Engines

| Feature | Floating-Point LBM / Fluid Solvers | Scalar / Byte-Array CA Libraries | `unsafe` SIMD Assembly Kernels | `Scientia-finita/automata` |
| :--- | :--- | :--- | :--- | :--- |
| **Microscopic Reversibility** | Broken on step 1 by float rounding | Only if second-order / block rule coded | Rule-dependent | **Exact `0`-bit-error round-trips over $10^4+$ chaotic steps** |
| **Memory Safety & Portability** | Varies (`C++` / `CUDA` pointers) | Safe but `1x` scalar throughput | Architecture-locked `unsafe` intrinsics | **`#![forbid(unsafe_code)]` portable `u64` SWAR (`182.11 Gcells/s`)** |
| **Thermodynamic Accounting** | Continuum viscosity approximations | Visual patterns only | Throughput only | **Exact $\log_2 \binom{64}{n}$ Boltzmann entropy + $2^{16}$-state Landauer heat** |
| **Formal Proof Pairing** | None | None | None | **Paired with `Finitum/Causality`, `Conservation`, `Landauer` in Lean 4.36.0** |

---

## Quickstart: Reproduce in 5 Seconds

Requires Rust `>= 1.85` (edition 2021):

```sh
cargo fmt --all -- --check
cargo clippy --all-targets -- -D warnings
cargo test --release
cargo run --release --bin finitum_automata_bench /tmp/automata_smoke.json
python3 scripts/check_spdx.py
```

Optional Python `abi3-py313` extension build:

```sh
cargo check --features python
```

---

## Modular Source Layout

- [`src/elementary.rs`](src/elementary.rs): 64-cells-per-`u64` SWAR engine for all 256 Wolfram elementary rules, 5-op Rule 30 fast path, OEIS A051023 center-column check, and causal light-cone verifier.
- [`src/reversible/mod.rs`](src/reversible/mod.rs) and [`src/reversible/lattice_gas.rs`](src/reversible/lattice_gas.rs): Bijective second-order Fredkin automata (`s_{t+1} = f(s_t) ^ s_{t-1}`) and 64-bit SWAR 2D Toffoli-Margolus `HppGas` / `Critters` periodic torus kernels.
- [`src/thermodynamics/mod.rs`](src/thermodynamics/mod.rs) and [`src/thermodynamics/landauer.rs`](src/thermodynamics/landauer.rs): Exact `u64` binomial coefficients $\binom{64}{k}$, coarse-grained Boltzmann and block-Shannon entropies, 1D/2D Loschmidt echo experiments, and exhaustive $2^K$-state Landauer collision audits.
- [`src/sha256.rs`](src/sha256.rs): Dependency-free FIPS 180-4 SHA-256 implementation matching `finitum_core` provenance digests byte-for-byte.

---

## Scope and Limits

- **4-direction HPP anisotropy vs Navier-Stokes:** The 2D Toffoli-Margolus `HppGas` rule operates on a square 4-velocity lattice to preserve exact 4-bit block bijectivity and demonstrate discrete Loschmidt reversibility; continuum isotropic hydrodynamics requires 6-velocity hexagonal FHP or D2Q9 lattice-Boltzmann formulations (covered in `tunnel-taught` and `physdeck` Deck 1).
- **Exhaustive Landauer state-space bound ($K \le 20$ bits):** `audit_finite_state_map` enumerates all $2^K$ microstates explicitly (`O(2^K)` time and `4 * 2^K` bytes for in-degree counts) and therefore caps exhaustive transition-table audits at `state_bits <= 20`.
- **Single-thread SWAR baseline:** All `182.11 Gcells/s` and `15.76 Gsites/s` figures measure deterministic single-core portable `u64` SWAR execution without multi-thread `rayon` partitioning or architecture-specific `AVX-512` `unsafe` intrinsics.

---

## License

Licensed under the [Apache License, Version 2.0](LICENSE). Dependency licenses are enforced via [`deny.toml`](deny.toml). See [NOTICE](NOTICE) and [CITATION.cff](CITATION.cff) for attribution and citation metadata.
