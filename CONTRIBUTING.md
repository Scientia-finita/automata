# Contributing to `Scientia-finita/automata`

Bug fixes, SWAR kernel refinements, and additional constructive lattice invariants are welcome.

## Toolchain Setup

Install a current stable Rust toolchain (`rustc >= 1.85`) with `rustfmt` and `clippy`. Python `>= 3.11` is used to run `scripts/check_spdx.py`.

## Verification Checklist Before Submitting a Pull Request

```sh
cargo fmt --all -- --check
cargo clippy --all-targets -- -D warnings
cargo test --release
cargo run --release --bin finitum_automata_bench /tmp/smoke.json
python3 scripts/check_spdx.py
```

If you have [`cargo-deny`](https://github.com/EmbarkStudios/cargo-deny) installed locally, also run:

```sh
cargo deny check
```

## Mandatory Standards

1. **No `unsafe` blocks:** `unsafe_code = "forbid"` is non-negotiable. Express bit-parallel kernels using safe `u64` bitwise operations and slice iterators (`split_at_mut`).
2. **Modular files (< 700 lines):** Keep individual `.rs` source files focused and under 700 lines.
3. **Minimal dependency tree & `Apache-2.0` compatibility:** Any dependency change must pass `deny.toml` license and advisory checks.
4. **SPDX and LF hygiene:** Every `.rs` and `.py` file must carry the two-line `Apache-2.0` SPDX header and LF (`\n`) line endings.
