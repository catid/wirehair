# How does Wirehair compare with RaptorQ?

Take a 1,441,792-byte message, split it into 1,024 packets of 1,408 bytes and simulate 50% loss. The sender benchmark prepares each codec and emits 512 repairs. The shared loss pattern drops 519 originals, so the first 1,024 inputs to each decoder are **505 originals and 519 repairs**.

In the [single-core comparison](../../results/wh3_vs_raptorq_9980x.csv), Wirehair decoded that message at **5.16 GB/s**, nanorq at **2.12 GB/s** and Rust raptorq at **1.17 GB/s**. See [benchmarks](../../BENCHMARKS.md) for other sizes, including a small message where nanorq decoded faster.

## What runs in the same process?

| CSV name | Implementation | Single-block comparison limit |
| --- | --- | --- |
| `wirehair_v3` | [Local C++ codec via Rust FFI](../../bindings/rust/wirehair-sys/) | 262,144 sources, up to 64 MiB per packet |
| `raptorq_rust` | [cberner/raptorq v2.0.2+](https://github.com/cberner/raptorq/tree/3bec7755fe01c9ad232355838d4a9cc56ca8f386) at [locked revision](Cargo.lock) `3bec7755` | 56,403 sources, up to 65,535 bytes per symbol |
| `nanorq_c` | [ursoid-tech/nanorq](https://github.com/ursoid-tech/nanorq/tree/873ce1827ab3c8941a37a2bb98a0f1ad19f129ed) at `873ce182` through a [C shim](csrc/nanorq_shim.c) | 56,403 sources. The core accepts a wider stride. |

The two RaptorQ implementations target [RFC 6330](https://www.rfc-editor.org/rfc/rfc6330). Its 16-bit symbol size makes **65,472 bytes** the largest multiple of 64 for a three-way comparison. At 65,536 bytes the harness exercises nanorq's lower-level API outside that wire limit.

Filter on `status = OK` and `verified = 1`. Rows marked `UNSUPPORTED_RFC6330_U16_T`, `UNSUPPORTED_RFC6330_K_MAX` or `SKIPPED_LOW_RAM` carry no measurement.

Each codec decodes its own repairs. They share the original message and packet IDs.

## Can I run it from this checkout?

The [driver](src/main.rs) imports `wirehair_sys`. Its [Cargo.toml](Cargo.toml) uses `wirehair-sys` as an alias for the [local package](../../bindings/rust/wirehair-sys/Cargo.toml). In a checkout with a path-only dependency, replace that line under `[dependencies]` with

```toml
wirehair-sys = { package = "purrfec-wirehair-sys", path = "../../bindings/rust/wirehair-sys" }
```

If [Cargo.lock](Cargo.lock) still lists `wirehair-sys` as the package, refresh it from the repository root. Check that the lockfile now names `purrfec-wirehair-sys` and review the dependency changes before timing.

```sh
cargo generate-lockfile --manifest-path bench/raptorq_shootout/Cargo.toml
cargo metadata --locked --format-version 1 --manifest-path bench/raptorq_shootout/Cargo.toml
```

The [native Wirehair benchmark](../../BENCHMARKS.md#how-do-i-measure-my-machine) builds independently. The Linux comparison wrapper expects Rust with edition 2024 support, C and C++20 compilers, Git, `taskset`, `objdump` and an AVX-512+GFNI machine. From the repository root, choose an available CPU and pass an **absolute output path**. The script changes directories and its default output overwrites the published CSV.

```sh
CORE=16 bench/raptorq_shootout/run_shootout.sh /tmp/wirehair-comparison.csv \
  --quick --only-k 64,1024 --only-s 1408 --only-loss 50
```

Remove the filters and `--quick` for the full run. The largest input alone occupies 16 GiB. The harness also holds packets, workspaces and output, so check available memory before running it.

<details><summary>Which settings control the run?</summary>

| Setting | Effect |
| --- | --- |
| `--only-k` | Defaults to `64,256,1024,4096,16384,56403,262144`. |
| `--only-s` | Defaults to `1408,65472,65536`. The default grid omits `K = 262144` at 65,472 bytes. |
| `--only-loss` | Defaults to `10,50,99`. |
| `--only-codec` | Comma-separated names from the table above. |
| `--quick` | Targets five timing samples and reduces recovery trial counts. |
| `--phase-budget-secs` | Sets the adaptive timing budget, normally 25 seconds per measurement. |
| `NANORQ_SRC_DIR` | Uses a local checkout. [build.rs](build.rs) checks its layout, so verify the revision yourself. |
| `NANORQ_DISABLE=1` | Omits the C implementation. |

[run_shootout.sh](run_shootout.sh) builds with `-C target-cpu=native` and runs `--verify-simd --require-avx512-gfni` before timing. Wirehair reports the selected kernel. The RaptorQ probes infer the label from CPU features.

The script also requires at least 100 ZMM `vgf2p8affineqb` instructions in the combined executable. That count cannot tell which instructions ran in each codec.

</details>

## What does the clock include?

[The driver](src/main.rs) fills the message deterministically, drops each original according to the requested loss rate and supplies surviving originals followed by ascending repair IDs. If the mask drops nothing, it removes the first original. Timed decode can request up to 32 extra repairs.

| CSV column | Work timed | Bytes counted |
| --- | --- | --- |
| `cold_enc_gbs` | Prepare the encoder and generate `max(1, floor(K × loss_pct / 100))` repairs in chunks of up to 4,096 | Original message |
| `full_dec_gbs` | Initialize, ingest from prepared input, solve and reconstruct, including retries | Original message |
| `batch_emit_gbs` | Generate `min(K, 4096)` repairs from prepared state | Repairs emitted |

The Rust RaptorQ encoder calls `SourceBlockEncodingPlan::generate` each time to bypass its plan cache. Wirehair and nanorq reuse allocated storage.

On receive, Wirehair copies input into reserved buffers inside the timer. Rust packet vectors are prepared before timing. These API costs matter when comparing small messages.

The driver checks every decoded byte, compares digests of the last cold-encode chunk and checks every repair in the separate batch timing. It reports median times and records the smaller of the encode and decode sample counts in `reps`. A first sample lasting at least 15 seconds can stand alone.

## Why do recovery percentages repeat across packet sizes?

The `succ_k0_pct`, `succ_k1_pct` and `succ_k2_pct` columns come from a separate **64-byte** sweep. They count successes by the time the receiver gets `K`, `K + 1` or `K + 2` packets. `extra_pkts_used` describes the timed run.

Count `oh_trials` **once per codec, K and loss rate**. The driver caches those results across sizes.

The [main CSV](../../results/wh3_vs_raptorq_9980x.csv) records 1,080 Wirehair trials, all successful at `K`. Each RaptorQ implementation succeeded in 1,062 of 1,065 trials at `K` and all 1,065 by `K + 1`. These are finite deterministic samples.

<details><summary>What does the memory estimate include?</summary>

`enc_ram_x` and `dec_ram_x` divide the corresponding byte estimates by the message size. Wirehair uses the message plus the queried arena. The C shim adds prepared state, working storage, matrix bytes and the larger of estimated and used schedule space to the message.

Rust RaptorQ uses a tracking global allocator. Its decode estimate subtracts unused packet buffers.

These estimates exclude parts of the benchmark process and use different accounting methods. The Rust allocator cannot count arbitrary native allocations, and the RaptorQ rows set `hot_alloc` to zero unconditionally. Use [Wh3Bench.cpp](../Wh3Bench.cpp) on an unsanitized glibc build to check Wirehair's native allocation behavior.

</details>
