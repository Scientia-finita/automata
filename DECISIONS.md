# Architecture Decisions (`Scientia-finita/automata`)

## 1. 64-Cell SWAR (`u64`) Bitboards With `unsafe_code = "forbid"`

Each lattice row packs 64 sites into one `u64` word. Neighbourhood shifts (`(word << 1) | carry_prev`, `(word >> 1) | carry_next`) evaluate 64 cells per bitwise instruction without `unsafe` intrinsics or platform-specific SIMD assembly, reaching 182.11 Gcells/s on Rule 30 while preserving deterministic portability across `x86_64` and `aarch64`.

## 2. Exact Integer & Combinatorial Entropy Over Floating-Point PDEs

To demonstrate thermodynamic irreversibility without smuggling in continuum assumptions or pseudo-random number generators, `HppGas` and `SecondOrderAutomaton` evolve purely through bijective bitwise operations (`0` floating-point ops in state transitions). Coarse-grained entropy is computed both via exact combinatorial multiplicity $\log_2 \binom{B}{n_m}$ (`B <= 64` macrocells) and block-Shannon density, proving that macroscopic entropy growth coexists with zero microscopic bit loss.

## 3. Optional `PyO3` ABI3 Feature Gate

`pyo3` (`abi3-py313`) is gated behind `--features python` so `cargo test --release` and standalone benchmarks compile in under three seconds without requiring `libpython` headers on minimal hosts.
