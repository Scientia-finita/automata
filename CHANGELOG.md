# Changelog

All notable changes to `Scientia-finita/automata` are documented in this file.

## [1.2.0] - 2026-12-21

### Added
- Added `NOTICE`, `deny.toml` (`cargo-deny` v2 license and advisory enforcement), `ARCHITECTURE.md`, `CONTRIBUTING.md`, `SECURITY.md`, `CHANGELOG.md`, `.github/pull_request_template.md`, and `scripts/check_spdx.py`.
- Enforced two-line `Apache-2.0` SPDX headers across all `.rs` and `.py` files and added `zizmor` workflow auditing plus `cargo-deny` checks in `.github/workflows/ci.yml`.
- Documented integration with `vericore`, `invaria`, and `physdeck` (`v1.2.0`).

### Changed
- Unified license from `MIT` to `Apache-2.0` across `LICENSE`, `Cargo.toml`, `CITATION.cff`, and `.zenodo.json`.
- Split `src/reversible.rs` into `src/reversible/mod.rs` and `src/reversible/lattice_gas.rs`, and split `src/thermodynamics.rs` into `src/thermodynamics/mod.rs` and `src/thermodynamics/landauer.rs`, keeping the public API unchanged and every source module under 650 lines.

## [1.0.0] - 2026-12-01

### Added
- Initial `#![forbid(unsafe_code)]` Rust release featuring 64-cell/word SWAR elementary rules (`182.11 Gcells/s` Rule 30), second-order reversible `Rule 30R` (`94.96 Gcells/s`), 2D Toffoli-Margolus `HppGas` and `Critters` block lattice gases (`15.76 Gsites/s`), exact combinatorial Boltzmann entropy, Loschmidt chamber experiments, $2^{16}$-state Landauer heat audits, and FIPS 180-4 SHA-256 provenance digests.
