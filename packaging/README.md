# Packaging & Release Guide

## Why macOS arm64 installs are zero-dependency

`crates/bmb-gpu/build.rs` compiles `shim/metal/*.metal` with `-mmacosx-version-min=15.0`
and embeds the resulting `bmb.metallib` bytes directly inside the `bmb` binary. A
release binary built on `macos-15` runs Metal GPU kernels on any Apple Silicon Mac (macOS 15+)
with **no Xcode, no Rust toolchain, and no `MetalToolchain` download**.

## Cutting a release

1. Tag the public repo (`git tag -a v0.2.0 -m "bmb v0.2.0" && git push origin v0.2.0`).
2. `.github/workflows/release.yml` builds and smoke-tests (`bmb doctor` + `bmb bench --tier quick` 41/41 PASS) release tarballs for:
   - `aarch64-apple-darwin-metal` (Apple Silicon + embedded Metal kernels)
   - `x86_64-unknown-linux-gnu`
   - `aarch64-unknown-linux-gnu`
3. Copy `packaging/homebrew/bmb.rb.template` into `baremetal-bioinformatics/homebrew-tap`
   at `Formula/bmb.rb` and fill in `VERSION` and the three `SHA256_*` checksums from the
   release job's `.sha256` files.

Users can then install and verify in two commands:

```bash
brew install baremetal-bioinformatics/tap/bmb
bmb doctor && bmb bench --tier quick
```
