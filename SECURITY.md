# Security Policy

## Supported Versions

| Version | Supported |
| :--- | :--- |
| `1.2.x` (`main`) | Yes |
| `< 1.2.0` | No |

## Security Guarantees and Scope

- **Memory safety:** `Cargo.toml` enforces `unsafe_code = "forbid"` across the library, benchmark binary, and unit tests.
- **Supply-chain auditing:** Dependency advisories, yanked crates, unknown registries, and license compliance are audited in CI via `cargo-deny` ([`deny.toml`](deny.toml)) and GitHub Dependency Review, while workflows are audited with `zizmor`.
- **Cryptographic note:** `src/sha256.rs` implements FIPS 180-4 SHA-256 for public scientific artifact provenance digests, not constant-time secret-key MAC authentication.

## Reporting a Vulnerability

Please report security or soundness vulnerabilities privately:

1. Use **GitHub Private Vulnerability Reporting** (`Security -> Report a vulnerability`) on `Scientia-finita/automata`, or
2. Email **`sicimzuhal@gmail.com`** with reproduction steps and affected versions.

Reports receive an acknowledgment within 72 hours.
