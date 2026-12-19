# Wirehair V3 vs RFC 6330 RaptorQ Shootout Harness

Self-contained, apples-to-apples single-thread (`1T`) shootout comparing **Wirehair V3 (`WIREHAIR_3.0`)** against two state-of-the-art, AVX-512+GFNI RFC 6330 RaptorQ implementations inside a single unified binary:

| Codec | Source & Pinned Revision | Language | Active x86-64 SIMD (Zen 5) | Single-Block Limits |
| :--- | :--- | :--- | :--- | :--- |
| **`wirehair_v3`** | Local tree (`bindings/rust/wirehair-sys`) | C++20 / C99 ABI | `AVX512_GFNI` | `K <= 262,144`, `S <= 64 MiB` |
| **`raptorq_rust`** | `cberner/raptorq` @ `3bec7755fe01c9ad232355838d4a9cc56ca8f386` (`v2.0.2+`) | Rust (`edition = 2024`) | `AVX512_GFNI` (`vgf2p8affineqb` 64B/insn) | `K <= 56,403`, `T <= 65,535` (RFC 6330 `u16`) |
| **`nanorq_c`** | `ursoid-tech/nanorq` @ `873ce1827ab3c8941a37a2bb98a0f1ad19f129ed` (MIT) | C11 (`libnanorq_core`) | `AVX512_GFNI` (`oblas_lite`, 64B align) | `K <= 56,403`, `T` (`u32` stride) |

## Fair End-to-End Methodology

All three codecs share identical deterministic payloads (`SplitMix64`), identical erasure masks (`10%`, `50%`, `99%` systematic loss), identical `Instant` timing, and strict output verification (every decoded message is checked byte-for-byte against the original message, timed cold encoding checks final-chunk packet digests against reference data, and standalone batch emission checks every emitted repair packet):

1. **Full End-to-End Cold Encode (`cold_enc_gbs`, `GB/s`, `1e9 B/s`):**
   - Fresh encoder initialization + full symbolic/algebraic solve + emitting all `n_rep = max(1, floor(K * loss_pct / 100))` repair symbols.
   - Explicitly bypasses `cberner/raptorq`'s internal static `SourceBlockEncodingPlan` cache (`SourceBlockEncodingPlan::generate(K)` + `SourceBlockEncoder::with_encoding_plan` + `repair_packets`) so every rep is genuinely end-to-end cold.
2. **Full End-to-End Decode (`full_dec_gbs`, `GB/s`, `1e9 B/s`):**
   - Fresh decoder initialization + ingesting `K` received packets (+ incremental extra repair packets if rank-deficient) + full reconstruction of all `K * S` output bytes, verified byte-for-byte (`out == msg`).
3. **Secondary CSV Metrics:**
   - `batch_emit_gbs`: Repair symbol generation throughput (`min(K, 4096)` repairs from ready intermediate symbols).
   - `enc_ram_x`, `dec_ram_x`: Peak live RAM overhead as multiples of message size `M = K * S` (Wirehair V3 exact arena + message with `0` hot allocations; `cberner/raptorq` measured via custom `GlobalAlloc` peak tracker; `nanorq_c` exact tight prepared arena + message).
   - `succ_k0_pct`, `succ_k1_pct`, `succ_k2_pct`: Cumulative byte-verified decode success rate at `K + 0`, `K + 1`, and `K + 2` received packets over deterministic multi-trial sweeps.

## RFC 6330 Protocol Ceiling Transparency

- **Symbol size `S`:** RFC 6330 Section 3.3.2 encodes `T` (symbol size) as a 16-bit integer (`T <= 65,535`), so `cberner/raptorq` cannot encode `S = 65,536 B`. The matrix therefore benchmarks:
  - `S = 1,408 B` (UDP MTU — all 3 codecs)
  - `S = 65,472 B` (maximum 64-byte-aligned RFC 6330 `u16` payload, `99.90%` of 64 KiB — all 3 codecs matched byte-for-byte)
  - `S = 65,536 B` (exact 64 KiB bulk — `wirehair_v3` & `nanorq_c`; `raptorq_rust` emits `UNSUPPORTED_RFC6330_U16_T`)
- **Block count `K`:** RFC 6330 caps single-block `K <= 56,403`; `K = 262,144` (`4.65x` larger) runs on `wirehair_v3` while both RaptorQ implementations emit `UNSUPPORTED_RFC6330_K_MAX`.

## One-Command Pinned Run (AMD Ryzen Threadripper 9980X)

```bash
export PATH="$HOME/.cargo/bin:$PATH"
CORE=16 bench/raptorq_shootout/run_shootout.sh results/wh3_vs_raptorq_9980x.csv
```

Optional flags forwarded after the CSV path:
- `--quick`: faster smoke run (`5` reps, smaller overhead trial counts)
- `--only-k 64,256,1024,4096,16384,56403,262144`
- `--only-s 1408,65472,65536`
- `--only-loss 10,50,99`
- `--only-codec wirehair_v3,raptorq_rust,nanorq_c`
- `--verify-simd --require-avx512-gfni`: probe CPU + codec SIMD dispatch and exit
- Environment overrides: `NANORQ_SRC_DIR=/path/to/nanorq` (skip git clone), `NANORQ_DISABLE=1` (build without C `nanorq`).
