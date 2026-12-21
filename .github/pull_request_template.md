## Summary

- **Module(s) touched:**
- **Physical or algorithmic invariant verified:**

## Verification Checklist

- [ ] `cargo fmt --all -- --check` and `cargo clippy --all-targets -- -D warnings` pass (`unsafe_code = "forbid"`)
- [ ] `cargo test --release` and `cargo run --release --bin finitum_automata_bench /tmp/smoke.json` succeed
- [ ] `python3 scripts/check_spdx.py` passes (two-line `Apache-2.0` SPDX headers and LF line endings)
- [ ] All source modules stay under 700 lines and prose contains zero em-dashes
