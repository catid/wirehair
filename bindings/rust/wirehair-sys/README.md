# Wirehair C bindings for Rust

`purrfec-wirehair-sys` exposes the 26 functions in the [`WIREHAIR_3.0` ABI](../../../abi/wirehair.map) as [Rust FFI declarations](src/lib.rs). For owned handles, checked slices and automatic cleanup, use the safe [`purrfec-wirehair` crate](../README.md).

## Where do the native sources come from?

[`build.rs`](build.rs) uses `cc` to compile the C++20 codec and its architecture-specific kernels separately. It looks for the root in this order.

1. `WIREHAIR_SRC_DIR`, if supplied. An invalid override stops the build.
2. The bundled `_csrc` directory.
3. An enclosing checkout with `include/wirehair/wirehair_v3.h` and `codec/v3/wh3_c_api.cpp`.

For a checkout build, run `cargo build -p purrfec-wirehair-sys` from `bindings/rust`. For packaging, [`stage_csrc.sh`](../stage_csrc.sh) replaces the staged copy with the checkout's headers, codec and license files. Package verification expects the bundled sources when no override is set.

## What must an FFI caller keep alive?

Query requirements with matching options and allocate separate 64-byte-aligned arenas for plans and handles. Keep each arena at its original address until all borrowers have finished. Retain any executor context, external output and borrowed encoder input for their required lifetimes.

Read the [C API contracts](../../../include/wirehair/wirehair_v3.h) and [integration examples](../../../docs/USAGE.md) before working with raw pointers, callbacks or reservations.
