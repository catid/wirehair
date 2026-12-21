# Wirehair V3 Go Bindings (`bindings/go`)

Idiomatic cgo bindings for **Wirehair V3 (`WIREHAIR_3.0`)** covering all 26 C99 exports (including reusable $`K`$-only `EncoderPlan` and Direct-Form $`W`$ tiny-$`K`$ emission across supported ISA backends) with zero external Go dependencies, strict per-TU SIMD ISA isolation, `cgocheck=2` compliance, and native C++ POSIX strip-parallel MT execution (`1..63` workers).

## Build, Test & Run

From the repository root:

```bash
cd bindings/go
go generate ./...   # compiles codec/v3/ into native/libwirehair_v3.a (no CMake required)
go test -v -race ./...
go run ./cmd/demo
```

To build against an out-of-tree Wirehair V3 checkout, set `WIREHAIR_SRC_DIR=/path/to/wirehair` before running `go generate ./...` (or `./build_native.sh`).
