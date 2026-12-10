# Build and release

Rust 1.100.1 is pinned in `rust-toolchain.toml`. Native build machines
need a C compiler for the libdeflate dependency. The runtime requires
AVX2 on x86_64 or NEON on aarch64.

```sh
cargo fmt --check
cargo clippy --locked --all-targets -- -D warnings
cargo test --locked
cargo test --release --locked
cargo package --locked
cargo publish --locked --dry-run
```

CI targets Linux x86_64 and aarch64, macOS x86_64 and aarch64, and Windows x86_64.
The Release workflow builds and smoke-tests the same native targets,
generates CycloneDX SBOMs and SHA-256 digests, and stages archives as
workflow artifacts. Linux musl and Windows aarch64
packages still require target and runtime validation.

A manual dispatch on a branch creates workflow artifacts for review.
A pushed vMAJOR.MINOR.PATCH tag matching Cargo.toml is the canonical
publication trigger. Compatibility and security jobs gate publication.
The crates.io job uses Trusted Publishing and the GitHub Actions
`crates-io` environment. A maintainer must register the new crate and
configure the trusted publisher for `ARyaskov/kira-umi`,
`release.yml`, and that environment before the first automated publish.
Use the registry's bootstrap procedure for new crates.

After successful crate publication, GitHub receives the tested archives
and their digests. To recover after a partial release, reuse the archived
build jobs and rerun the failed jobs. Upload compares existing assets
byte for byte before reusing them and fails on differences.

See [crates.io Trusted Publishing](https://crates.io/docs/trusted-publishing).
