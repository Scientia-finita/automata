# automata · *Perfume in a Room*

[![ci](https://github.com/Scientia-finita/automata/actions/workflows/ci.yml/badge.svg)](https://github.com/Scientia-finita/automata/actions/workflows/ci.yml)

**Part of [Scientia Finita](https://github.com/Scientia-finita)** · **Machine-checked proofs:** [Scientia-finita/proofs](https://github.com/Scientia-finita/proofs) · **Author:** [Zuhal Karadavut](https://zuhalsicimkaradavut.com)

### The Question

Open a bottle of perfume in the corner of a quiet room. Within minutes it fills the air—and you will never see it gather itself back into the bottle.

Yet the microscopic collisions between molecules are **reversible**: play a video of two billiard balls colliding in reverse, and it obeys the exact same law. How can a world built out of reversible, finite rules produce a one-way arrow of time without invoking probabilities, continuum calculus, or infinity?

This crate answers that question in safe, dependency-minimal Rust (`unsafe_code = "forbid"`), packing 64 lattice sites into each `u64` machine word:

1. **Speed:** Evaluates Wolfram's Rule 30 at **182.11 billion cell updates per second** on one laptop CPU (`1,016.9x` faster than scalar code), confirming zero violations of the $c \le 1$ causal light-cone across 8,192 cells and 2,048 steps.
2. **Perfume in a Room (`HppGas` 2D Reversible Lattice Gas, zero floats):** Confines **8,258** particles to the left half of a $256 \times 128$ chamber. Every step is a 4-bit reversible rule that loses **0.0 bits** of microscopic information and conserves all **8,258** particles—yet coarse-grained Boltzmann entropy climbs steadily from **29.94** to **46.49 bits per macrocell** as **3,853** particles rush into the empty half.
3. **Reversing Time—and the Butterfly's Wing:** Flip the velocity phase and step backward: **all 8,258 particles fly back into the left half (`0` particles left in the room, `0` bit errors)**. Repeat the exact same experiment, but flip **one single bit** before reversing time: **3,147 bits diverge** and **49 particles stay stranded** in the room. Time looks irreversible not because nature forgets, but because reversing it requires knowing every single bit.
4. **Landauer's Heat Cost (`k_B T ln 2`):** Exhaustively audits $2^{16} = 65,536$-state spaces at $300\text{ K}$ ($2.871\text{ zJ/bit}$). Every reversible automaton (`Rule 30R`, `HppGas`, `Critters`) erases **0.0 bits/step** (`0.0 zJ`), whereas irreversible `Rule 30` erases **0.0713 bits/step** (`0.205 zJ`) and `Rule 90` erases **2.0000 bits/step** (`5.742 zJ`).

Every number above comes from [`results/automata_thermodynamics.json`](results/automata_thermodynamics.json) (`SHA-256: 3f7ede30...`).

---

### Reproduce in 5 Seconds

```sh
cargo test --release
cargo run --release --bin finitum_automata_bench
```

---

### Measured Results (`AMD Ryzen 7 5800HS`, `rustc 1.100.1`)

| Experiment | Metric | Measured Value |
| :--- | :--- | ---: |
| **Rule 30 (`u64` SWAR vs scalar)** | Cell updates / second (`Speedup`) | **182.11 Gcells/s** (`1,016.9x`) |
| **General 256-rule 8-minterm SWAR** | Cell updates / second | **58.02 Gcells/s** |
| **1D Reversible `Rule 30R` (`10,000` steps out & back)** | Throughput / Round-trip bit errors | **94.96 Gcells/s** / **0 errors** |
| **1D Reversible `Rule 30R` + 1-bit defect** | Divergent bits after reversal | **4,065 bits** |
| **2D `HppGas` Chamber Expansion (`0` floats)** | Conserved particles / Vacuum fill | **8,258** / **3,853 particles** |
| **2D `HppGas` Exact Time Reversal** | Stranded vacuum particles / Bit errors | **0** / **0** |
| **2D `HppGas` Reversal After 1-Bit Flip** | Stranded vacuum particles / Divergent bits | **49** / **3,147 bits** |

---

### Source Layout (`4` Core Modules)

- [`src/elementary.rs`](src/elementary.rs) — 64-cell/word SWAR engine for all 256 Wolfram elementary rules, OEIS A051023 check, and causal light-cone analyzer.
- [`src/reversible.rs`](src/reversible.rs) — Bijective second-order automata (`s_{t+1} = f(s_t) ^ s_{t-1}`) and 2D Margolus `HppGas` / `Critters` block lattice gases.
- [`src/thermodynamics.rs`](src/thermodynamics.rs) — Combinatorial Boltzmann $\log_2 \binom{B}{n}$ and block-Shannon coarse-grained entropies, Loschmidt chamber experiments, and exhaustive $2^K$ Landauer collision tables.
- [`src/sha256.rs`](src/sha256.rs) — Dependency-free FIPS 180-4 SHA-256 implementation matching `finitum_core` provenance digests byte-for-byte.
