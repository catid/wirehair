# Wirehair V3 Rust Bindings (`purrfec-wirehair` + `purrfec-wirehair-sys`)

Zero-CMake, safe, idiomatic Rust bindings for **Wirehair V3 (`WIREHAIR_3.0`)**.

- **`purrfec-wirehair-sys`**: Compiles `codec/v3/` directly via `cc` with strict per-TU ISA isolation (`-std=c++20 -fno-exceptions -fno-rtti -fno-lto`) and exposes all 26 `WIREHAIR_3.0` C99 symbols across supported ISA backends (including runtime-gated `NEON_PMULL`).
- **`purrfec-wirehair`**: Zero-`unsafe` public API covering `Descriptor`, reusable `K`-only `EncoderPlan` (with Direct-Form `W` tiny-`K` fastpath), `Encoder`, shared `Arc<ThreadPool>`, `Decoder`, RAII zero-copy `ReservedSlot<'a>`, external zero-copy output buffers, and built-in synchronous `1T`/`MT` execution (`1..=63` workers).

## Build, Test & Run

From the repository root (automatic source discovery):

```bash
cd bindings/rust
cargo test --release
cargo clippy --all-targets -- -D warnings
cargo run --release --example demo
```

To point at an out-of-tree Wirehair V3 checkout, set `WIREHAIR_SRC_DIR=/path/to/wirehair`.
