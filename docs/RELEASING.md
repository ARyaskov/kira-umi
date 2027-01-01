# Build and release

## Compiler and CPU support

Build with Rust >= 1.100.1. The `rust-version` field in `Cargo.toml` declares
the minimum supported Rust version. The checkout uses that compiler via
`rust-toolchain.toml`. To check another installed toolchain, use an explicit
override such as `cargo +1.101.0 test --locked --test pbmc`.

The library core builds with `cargo build --locked --no-default-features`.
Both the `bam` feature and the default CLI require a C compiler for
libdeflate. Runtime detection selects AVX2 on compatible x86_64 hosts,
NEON on compatible aarch64 hosts and a scalar kernel elsewhere.
The archive suffixes `avx2` and `neon` identify the target's acceleration
path. The scalar fallback is included in both builds.

## Preflight

Run the following from the repository root with Python 3.12 or later. The feature checks build
each configuration, validate its dependencies and run the PBMC example
and Rustdoc tests. The archive smoke test also checks the two expected
directional families in the six-read PBMC fixture.

```sh
cargo fmt --check
cargo clippy --locked --all-targets -- -D warnings
python3 -B scripts/check_features.py core
python3 -B scripts/check_features.py bam
python3 -B scripts/check_features.py cli
cargo test --locked
cargo test --release --locked
cargo package --locked
python3 -B scripts/check_package.py
cargo publish --locked --dry-run
```

CI targets Linux x86_64 and aarch64, macOS x86_64 and aarch64, and Windows x86_64.
The Release workflow builds and smoke-tests the same native targets,
generates CycloneDX SBOMs and SHA-256 digests, and stages archives as
workflow artifacts. Linux musl and Windows aarch64
packages still require target and runtime validation.

## Publishing

A manual dispatch on a branch creates workflow artifacts for review.
A pushed vMAJOR.MINOR.PATCH tag matching Cargo.toml is the canonical
publication trigger. Compatibility and security jobs gate publication.
The crates.io job uses Trusted Publishing and the GitHub Actions
`crates-io` environment. The [first publication](https://doc.rust-lang.org/cargo/reference/publishing.html)
requires a maintainer account. Configure Trusted Publishing for
`ARyaskov/kira-umi`, `release.yml` and `crates-io` before a later automatic
publication. The workflow skips upload when the version already exists.

After successful crate publication, GitHub receives the tested archives
and their digests. To recover after a partial release, reuse the archived
build jobs and rerun the failed jobs. Upload compares existing assets
byte for byte before reusing them and fails on differences.

See [crates.io Trusted Publishing](https://crates.io/docs/trusted-publishing).
