# Wirehair V3 Rust Bindings (`wirehair` + `wirehair-sys`)

Zero-CMake, safe, idiomatic Rust bindings for **Wirehair V3 (`WIREHAIR_3.0`)**.

- **`wirehair-sys`**: Compiles `codec/v3/` directly via `cc` with strict per-TU ISA isolation (`-std=c++20 -fno-exceptions -fno-rtti -fno-lto`) and exposes all 24 `WIREHAIR_3.0` C99 symbols across all 8 ISA backends (including runtime-gated `NEON_PMULL`).
- **`wirehair`**: Zero-`unsafe` public API covering `Descriptor`, reusable $`K`$-only `EncoderPlan` (with Direct-Form $`W`$ tiny-$`K`$ fastpath), `Encoder`, lifetime-checked `BorrowedEncoder<'a>`, `Decoder`, RAII zero-copy `ReservedSlot<'a>`, external zero-copy output buffers, and built-in synchronous `1T`/`MT` execution (`1..=63` workers).

## Build, Test & Run

From the repository root (automatic source discovery):

```bash
cd bindings/rust
cargo test --release
cargo clippy --all-targets -- -D warnings
cargo run --release --example demo
```

To point at an out-of-tree Wirehair V3 checkout, set `WIREHAIR_SRC_DIR=/path/to/wirehair`.
