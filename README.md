# <img src="docs/logo.svg" alt="Wirehair logo" width="64" height="64" align="absmiddle">&nbsp; Wirehair V3 — Fast, Rateless Erasure Coding in C/C++

**Wirehair V3 (`WIREHAIR_3.0`)** recovers lost packets without retransmitting specific blocks. Split any message into $`K`$ packets (`2 <= K <= 262,144`, unpadded `7 B <= S <= 64 MiB`), stream original packets plus freshly generated repairs across 32-bit IDs, and any receiver collecting $`K`$ distinct packets reconstructs the exact original bytes in arbitrary arrival order (`~99.99998%` empirical exact-$`K`$ recovery across `1.5e8` trials; any rare rank deficit or pencil singularity resolves cleanly with a few additional repairs, typically `+1..2` packets).

- **Beats RFC 6330 RaptorQ (`1T`, `1,408 B`, `50%` loss, `AVX-512+GFNI`, `PGO=OFF`):** **`3.26×–4.41×`** faster cold encode and **`3.53×–4.62×`** faster full decode than `cberner/raptorq` (**`1.80×–2.41×`** / **`2.02×–2.59×`** vs. `nanorq`) across `K = 1,024–56,403` (winning every `K >= 64` encode & decode cell), using **`1.08×–1.13×`** RAM vs. `4.13×–4.28×` / `2.73×–2.77×`.
- **Up to 2.9× faster than Wirehair V2 & 4.1× larger blocks:** `1.75×–2.73×` faster cold encode and `1.48×–2.87×` faster full decode vs. V2 (`K = 64–60,000`), scaling to **`K = 262,144`** (`4.65×` RFC 6330 `K_max = 56,403`).
- **Multi-core & zero hot-path allocations:** Caller-owned 64-byte arenas (`hot_alloc = 0`) hit **`27.09 GB/s`** cold encode / **`19.36 GB/s`** full decode (`8T`, `65,536 B`) and **`12.95`** / **`10.11 GB/s`** (`8T`, `1,408 B`).
- **Portable SIMD (x86-64 & ARM64) & 100% `WIREHAIR_2.0` ABI:** 7 SIMD backends (`AVX-512+GFNI`, `AVX-512`, `AVX2+GFNI`, `AVX2`, `SSSE3`, `ARMv8+Crypto NEON_PMULL` with isolated runtime-gated `+sha3` `EOR3`, `ARMv8.0-A NEON`) + `Scalar` (`-fno-exceptions -fno-rtti`), preserving all `53` `WIREHAIR_2.0` exports alongside `24` `WIREHAIR_3.0` exports.

---

## Wirehair V3 vs. RFC 6330 RaptorQ

Pinned `1T` shootout on an idle **AMD Ryzen Threadripper 9980X** (`AVX-512+GFNI` verified on all 3 codecs, `50%` loss, strictly one-shot **Cold Encode** & **Full End-to-End Decode**, byte-exact verified; `results/wh3_vs_raptorq_9980x.csv`):

| $`K`$ | Wirehair V3 (Enc / Dec) | `nanorq` (Enc / Dec) | `cberner/raptorq` (Enc / Dec) | RAM (V3 / nrq / rq) |
| :---: | :---: | :---: | :---: | :---: |
| `64` | **4.14 / 3.44 GB/s** | 3.46 / 3.37 GB/s | 1.68 / 1.71 GB/s | **1.89×** / 3.34× / 5.08× |
| `256` | **5.12 / 4.83 GB/s** | 3.61 / 3.41 GB/s | 1.55 / 1.52 GB/s | **1.32×** / 2.89× / 4.42× |
| `1,024` | **5.47 / 5.34 GB/s** | 2.51 / 2.26 GB/s | 1.29 / 1.24 GB/s | **1.13×** / 2.77× / 4.28× |
| `4,096` | **4.39 / 4.39 GB/s** | 2.11 / 2.17 GB/s | 1.21 / 1.24 GB/s | **1.09×** / 2.73× / 4.15× |
| `16,384` | **2.50 / 2.77 GB/s** | 1.39 / 1.27 GB/s | 0.77 / 0.69 GB/s | **1.08×** / 2.73× / 4.13× |
| `56,403` | **1.70 / 1.73 GB/s** | 0.71 / 0.67 GB/s | 0.39 / 0.37 GB/s | **1.08×** / 2.74× / 4.19× |
| `262,144` | **1.07 / 1.08 GB/s** | — | — | **1.09×** / — / — |

*`S = 1,408 B`, `PGO=OFF` (`—` exceeds RFC 6330 `K_max = 56,403`). At bulk `S = 65,472 B` (max 64B-aligned `u16` size for `cberner/raptorq`, `K = 64–56,403`, `50%` loss), Wirehair V3 runs **`2.12–5.13 GB/s`** enc / **`2.55–6.71 GB/s`** dec (`1.63×–3.51×` / `1.99×–4.05×` vs. `cberner/raptorq`, `1.04×–2.31×` / `1.54×–2.66×` vs. `nanorq`) at **`1.00×–1.52×`** RAM (`1.00×–1.04×` at `K >= 1,024`) vs. `3.02×–3.45×` / `2.03×–2.46×`, with `100.00%` `K+0` recovery across all `60` V3 cells (`0` hot allocs).*

![Wirehair V3 vs RFC 6330 RaptorQ](docs/charts/wh3_vs_raptorq.png)

---

## Wirehair V3 vs. V2/V1 & Multi-Thread Scaling

Measured with `Wh3Bench` on the same **9980X** (`AVX-512+GFNI`, `50%` loss, strictly **Cold Encode** & **Full Decode**; `results/wh3_final_release_9980x.csv`):

### Single-Thread Throughput (`S = 1,408 B`, `50%` Loss)

| $`K`$ | Size | V3 Enc / Dec (GB/s) | V2 Enc / Dec (GB/s) | V1 Enc / Dec (GB/s) | V3 vs V2 |
| :---: | :---: | :---: | :---: | :---: | :---: |
| `64` | `90 KB` | **3.84 / 3.12** | 2.14 / 2.11 | 3.38 / 1.50 | **1.79× / 1.48×** |
| `256` | `360 KB` | **5.35 / 5.25** | 1.96 / 1.83 | 3.84 / 1.54 | **2.73× / 2.87×** |
| `1,024` | `1.4 MB` | **4.89 / 4.78** | 2.13 / 1.92 | 2.62 / 1.32 | **2.30× / 2.49×** |
| `4,096` | `5.8 MB` | **3.94 / 3.82** | 1.73 / 1.75 | 2.15 / 1.15 | **2.28× / 2.18×** |
| `16,384` | `23.1 MB` | **2.43 / 2.14** | 1.39 / 1.08 | 1.20 / 0.73 | **1.75× / 1.99×** |
| `60,000` | `84.5 MB` | **1.60 / 1.60** | 0.78 / 0.61 | 0.62 / 0.42 | **2.05× / 2.63×** |
| `65,536` | `92.3 MB` | **1.58 / 1.55** | — | — | — |
| `262,144` | `369 MB` | **1.02 / 1.08** | — | — | — |

![Wirehair V3 1T Cold Encode and Full Decode vs V2 and V1](docs/charts/wh3_1t_vs_v1_v2.png)

### Multi-Thread Scaling (`8T` / `63T`, `50%` Loss)

| Workload | $`K`$ | Threads | Cold Encode | Full Decode | RAM |
| :--- | :---: | :---: | :---: | :---: | :---: |
| MTU (`1,408 B`) | `1,024` | `8T` | **12.95 GB/s** | **10.11 GB/s** | `1.55×` |
| MTU (`1,408 B`) | `4,096` | `8T` | 9.58 GB/s | 6.43 GB/s | `1.48×` |
| MTU (`1,408 B`) | `16,384` | `63T` | 7.20 GB/s | 4.28 GB/s | `2.18×` |
| MTU (`1,408 B`) | `60,000` | `63T` | 5.30 GB/s | 3.53 GB/s | `2.16×` |
| MTU (`1,408 B`) | `262,144` | `63T` | 3.27 GB/s | 2.42 GB/s | `1.60×` |
| Bulk (`65,536 B`) | `64` | `8T` | **27.09 GB/s** | **19.36 GB/s** | `1.66×` |
| Bulk (`65,536 B`) | `1,024` | `8T` | 11.71 GB/s | 10.94 GB/s | **`1.07×`** |
| Bulk (`65,536 B`) | `16,384` | `8T` | 11.67 GB/s | 8.31 GB/s | **`1.01×`** |

![Wirehair V3 Multi-Thread Scaling](docs/charts/wh3_mt_scaling.png)

### Loss-Rate Stability (`10%`–`99%`) & Multi-ISA Dispatch

At `1T` `S = 1,408 B`, `99%`-loss full decode retains **`85.5%–100.0%`** of `10%`-loss speed (`70.0%–87.8%` at `65,536 B`), while `1T` zero-copy arena overhead (`32` extra slots) stays at **`8.5%–9.5%`** for all `K >= 4,096` (`0.4%–3.7%` for `65,536 B` at `K = 1,024–16,384`).

![Wirehair V3 Full Decode Loss Stability and Zero-Copy RAM Overhead](docs/charts/wh3_loss_and_ram.png)

All 8 ISA backends emit **bit-exact identical packets** (`results/wh3_final_isa_9980x.csv`, `K = 4,096`, `1,408 B`, `50%` loss, `1T`; plus `ARMv8.0-A NEON` and runtime-gated `+crypto` `NEON_PMULL` on ARM64):

| Runtime ISA | Cold Encode | Full Decode |
| :--- | :---: | :---: |
| `Scalar` (C++20) | 1.03 GB/s (`1.0×`) | 1.01 GB/s (`1.0×`) |
| `SSSE3` | 2.23 GB/s (`2.2×`) | 2.12 GB/s (`2.1×`) |
| `AVX2` | 3.21 GB/s (`3.1×`) | 3.00 GB/s (`3.0×`) |
| `AVX2+GFNI` | 3.47 GB/s (`3.4×`) | 3.29 GB/s (`3.3×`) |
| `AVX-512` | 3.64 GB/s (`3.5×`) | 3.55 GB/s (`3.5×`) |
| **`AVX-512+GFNI`** | **3.84 GB/s (`3.7×`)** | **3.80 GB/s (`3.7×`)** |

![Wirehair V3 Multi-ISA Speedup](docs/charts/wh3_isa_speedup.png)

### ARM64 Performance (Linux Neoverse-V2 & Apple Silicon)

Unified ARM64 optimization combines an isolated runtime-gated `FEAT_SHA3` (`EOR3`) kernel leaf (strictly gated on `PMULL` + `SHA3`, keeping baseline `ARMv8.0-A NEON` free of `PMULL64`, `EOR3`, SVE, and Q-register spills), `40`-op `BSL`/`SLI`/`SRI` bit-transposes, gather-gated sparse-pivot prefetch, paired wide-strip staging, 4-vector unaligned NEON `GF256`, and NEON `K = 6` `PMULL` (`50%` loss, `PGO=OFF`):

| Platform | Workload (`50%` Loss) | Throughput | Speedup |
| :--- | :--- | :---: | :---: |
| **Linux ARM64 (Neoverse-V2)** | `S = 1,408 B`, `K = 1,024`, `1T` warm encode | **2.18 GB/s** | **`2.14×`** |
| **Linux ARM64 (Neoverse-V2)** | `S = 1,408 B`, `K = 1,024`, `8T` / `24T` warm encode | **12.94 / 12.89 GB/s** | **`1.98×`** |
| **Linux ARM64 (Neoverse-V2)** | `S = 1,408 B`, `K = 4,096`, `24T` warm encode | **29.51 GB/s** | **+27.6%** |
| **Linux ARM64 (Neoverse-V2)** | `S = 65,536 B`, `K = 4,096` / `16,384`, `1T` decode | **1.44 / 1.18 GB/s** | **`2.35×` / `2.55×`** |
| **Linux ARM64 (Neoverse-V2)** | `S = 65,536 B`, `K = 1,024`, `24T` encode / decode | **28.31 / 33.15 GB/s** | **+62.3% / +11.1%** |
| **Apple Silicon (M5 Max)** | `S = 1,408 B`, `K = 1,024`, `1T` / `8T` warm encode | **3.94 / 16.06 GB/s** | **+85% / +86%** |
| **Apple Silicon (M5 Max)** | `S = 65,536 B`, `K = 4,096` / `16,384`, `1T` decode | **3.04 / 3.08 GB/s** | **+105% / +108%** |

*On Neoverse-V2, legacy `WH2` also gains `+11%–19%` encode/decode, 4-vector unaligned NEON `GF256` gains `+22%–24%` (`1.33×` on 12-destination fused ops), and `K = 6` NEON `PMULL` reaches `1.35×`.*

---

## What's New in Wirehair V3

1. **Exact-Weight `6` / `5` Sparse + LDPC Peel, `32/48`-Row Pencil & Reusable `WirehairV3EncoderPlan`:** Keeps almost all payload work in binary XOR while solving only `32` or `48` dense rows over 64-bit lanes — eliminating byte-field tables, keeping 4-term leading-order exact-$`K`$ failure estimates strictly below $`10^{-6}`$ ($`2.20 \times 10^{-7}`$ observed across $`1.5 \times 10^8`$ Monte Carlo trials; `0 / 262,143` encoder `BadSeed` at `seed = 0`), and amortizing symbolic compilation via bitwise-immutable in-process $`K`$-only `WirehairV3EncoderPlan` handles shareable across threads (with sub-microsecond lazy-reduction Direct-Form $`W`$ emission for $`K \le 32`$).
2. **4.1× Larger Blocks (`K = 262,144`) & Zero-Allocation Arenas:** Scales to `262,144` packets (`24` `WIREHAIR_3.0` C99 exports), runs 64-byte strips across caller thread pools (up to `63` workers), and decodes zero-copy directly into caller memory (`hot_alloc = 0`).
3. **Unpadded Wire Sizes (`7 B .. 64 MiB`) & 7 SIMD Backends (`8` ISAs):** Sends exact packet lengths with zero padding across `AVX-512+GFNI`, `AVX-512`, `AVX2+GFNI`, `AVX2`, `SSSE3`, `ARMv8+Crypto NEON_PMULL` (with isolated runtime-gated `+sha3` `EOR3`), `ARMv8.0-A NEON`, and `Scalar`.
4. **Zero-Bloat Surplus Prevalidation (`checks_only`):** When receivers buffer surplus packets beyond $`K`$ (e.g., batched `recvmmsg()` socket drains), read-only prevalidation verifies all binary and heavy-pencil consistency checks across every strip and tail while skipping redundant full-payload reconstruction across all x86-64, ARM64, and scalar kernels (`+0 B` plan/arena/peak-frame growth, unchanged exact-$`K`$ path) — delivering **`1.11×–1.16×`** end-to-end decode speedup on batched `B = 4` (`10%` loss, `S = 1,408–8,192 B`; `1.09×–1.12×` at `1,500 B` Ethernet MTU) and **`1.27×`** end-to-end (**`1.31×–1.32×`** `try_decode`) at bulk `S = 65,536 B` (`K = 1,024`, `+1` surplus), with `0%` fault-rejection overhead.

---

## Quick Start

Requires CMake 3.15+ and C++20 (`-DBUILD_SHARED_LIBS=ON` for shared libs). Link via `wirehair::wirehair` (CMake) or `$(pkg-config --cflags --libs wirehair)`:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j && ctest --test-dir build --output-on-failure
```

**Opt-in PGO (`WH_PGO_MODE=OFF` by default):** Configure `-DWH_PGO_MODE=GENERATE`, train across balanced `K` values including `Pc32` (`K >= 58,369`), then rebuild in the same build directory (required for GCC `.gcda` matching) with `-DWH_PGO_MODE=USE`. On `Clang 20` (`results/wh3_vs_raptorq_pgo_9980x.csv`, `1,408 B`, `50%` loss), balanced PGO reaches **`4.57 / 3.72 GB/s`** at `K = 64`, **`5.59 / 5.32 GB/s`** at `K = 256`, and **`5.63 / 5.58 GB/s`** at `K = 1,024`.

### Minimal C99 / C++20 Example (`<wirehair/wirehair_v3.h>`)

Pass 64-byte-aligned arenas and an `external_output_buf` of `>= K * block_bytes` bytes (re-encode updated buffers via `wirehair_v3_encoder_encode_block()`; supply `parallel_for` in `exec` for multi-threading):

```c
#include <wirehair/wirehair_v3.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void* alloc64(size_t n, void** raw) {
    *raw = malloc(n + 64u);
    return *raw ? (void*)(((uintptr_t)*raw + 63u) & ~(uintptr_t)63u) : NULL;
}

int main(void) {
    const uint64_t msg_len = 1000000u; /* Partial final block = 320 B */
    const uint32_t blk_len = 1408u;    /* Any 7 <= S <= 67,108,864 B */
    const uint64_t out_len = ((msg_len - 1u) / blk_len + 1u) * (uint64_t)blk_len;
    uint8_t* msg = (uint8_t*)malloc((size_t)msg_len);
    uint8_t* out = (uint8_t*)malloc((size_t)out_len);
    void *eraw = NULL, *draw = NULL, *ea = NULL, *da = NULL;
    WirehairV3Encoder* enc = NULL;
    WirehairV3Decoder* dec = NULL;
    WirehairV3Descriptor desc;
    WirehairV3Requirements er, dr;
    WirehairV3EncoderOptions eo;
    WirehairV3DecoderOptions dop;
    WirehairV3Result r = WirehairV3_Success;
    uint8_t pkt[1408];
    uint32_t plen = 0u, id = 0u;
    uint64_t rlen = 0u;
    int rc = 1;

    if (!msg || !out) goto done;
    for (size_t i = 0; i < (size_t)msg_len; ++i) msg[i] = (uint8_t)(i * 131u + 17u);
    if ((r = wirehair_v3_descriptor_init(&desc, WIREHAIR_V3_PROFILE_DEFAULT,
                                         msg_len, blk_len, 0x12345678u)) != WirehairV3_Success) goto done;

    memset(&eo, 0, sizeof(eo));
    eo.struct_bytes = (uint32_t)sizeof(eo);
    eo.options_version = WIREHAIR_V3_API_VERSION;

    memset(&dop, 0, sizeof(dop));
    dop.struct_bytes = (uint32_t)sizeof(dop);
    dop.options_version = WIREHAIR_V3_API_VERSION;
    dop.max_extra_repairs = 16u;
    dop.external_output_buf = out;
    dop.external_output_bytes = out_len;

    if ((r = wirehair_v3_encoder_requirements(&desc, &eo, &er)) != WirehairV3_Success) goto done;
    if ((r = wirehair_v3_decoder_requirements(&desc, &dop, &dr)) != WirehairV3_Success) goto done;
    ea = alloc64((size_t)er.arena_bytes, &eraw);
    da = alloc64((size_t)dr.arena_bytes, &draw);
    if (!ea || !da) goto done;
    if ((r = wirehair_v3_encoder_init(&desc, msg, &eo, ea, (size_t)er.arena_bytes, &enc)) != WirehairV3_Success) goto done;
    if ((r = wirehair_v3_decoder_init(&desc, &dop, da, (size_t)dr.arena_bytes, &dec)) != WirehairV3_Success) goto done;

    for (id = 0u; id < UINT32_MAX; ++id) { /* Drop even systematic packets (50% loss) */
        if (id < er.block_count && (id & 1u) == 0u) continue;
        if ((r = wirehair_v3_encoder_emit_packet(enc, id, pkt, sizeof(pkt), &plen)) != WirehairV3_Success) goto done;
        r = wirehair_v3_decoder_push_packet(dec, id, pkt, plen);
        if (r == WirehairV3_Success) break;
        if (r != WirehairV3_NeedMore) goto done;
    }
    if (r != WirehairV3_Success) goto done;
    r = wirehair_v3_decoder_recover(dec, out, msg_len, &rlen);
    if (r != WirehairV3_Success || rlen != msg_len || memcmp(msg, out, (size_t)msg_len) != 0) goto done;
    printf("Recovered %llu bytes via %s\n", (unsigned long long)rlen,
           wirehair_v3_active_isa_name(WirehairV3Isa_Auto));
    rc = 0;
done:
    if (rc != 0) fprintf(stderr, "Wirehair V3 error: %s\n", wirehair_v3_result_string(r));
    free(eraw); free(draw); free(msg); free(out);
    return rc;
}
```

Stage `recvfrom()` payloads zero-copy via `wirehair_v3_decoder_reserve_slot` / `_commit_slot` / `_try_decode`, or amortize small-$`K`$ encoding across arbitrary packet sizes with `wirehair_v3_plan_init` + `wirehair_v3_encoder_init_with_plan`. Wirehair V3 is a pure erasure codec without an internal MAC or CRC; carry `(profile_id, message_bytes, block_bytes, seed)` and packet payloads inside an authenticated or integrity-checked transport frame (e.g., AEAD / QUIC / DTLS / link CRC). Legacy `<wirehair/wirehair.h>`, `_k6.h`, and `_small.h` (`53` `WIREHAIR_2.0` exports) remain 100% compatible.

| Language | Path | Quick Test |
| :--- | :--- | :--- |
| **Rust** | [`bindings/rust/`](bindings/rust/) | `cd bindings/rust && cargo test` |
| **Go** | [`bindings/go/`](bindings/go/) | `cd bindings/go && go generate ./... && go test -race ./...` |
| **Python** | [`bindings/python/`](bindings/python/) | `pip install ./bindings/python && python3 -P bindings/python/demo.py` |

---

## How Wirehair V3 Works

Wirehair V3 maps a $`K`$-packet message onto a compact intermediate array so each packet equation combines exact weight `6` ($`K \le 1{,}024`$) or `5` ($`K \ge 1{,}025`$) intermediate blocks (`5` or `4` binary XORs). Solving starts with a deterministic SipHash-2-4 **exact-weight `6`/`5` sparse + LDPC peel** that clears nearly all equations in pure XOR, followed by `M4RI` binary RREF on the small inactive core. Only the final `32` or `48` heavy rows use finite-field math — a binary matrix pencil $`A_f \oplus \theta B_f`$ over $`\mathbb{F}_{2^{64}}`$ compiled into cyclic Krylov companion chains (mean `2.00`) so every 64-byte strip runs independently via `VGF2P8AFFINEQB` or 4-bit nibble tables (`VPSHUFB`/`VQTBL1Q_U8`), with unpadded tails over $`\mathbb{F}_{2^{56}}\text{..}\mathbb{F}_{2^{112}}`$. Full proofs and wire specs live in **[math.md](math.md)** and **[math_details.md](math_details.md)** (`docs/math/`).

---

## Credits & Prior Art

Created by **Christopher A. Taylor** (`catid/wirehair`, **BSD 3-Clause**). Builds on fountain & Raptor coding (Luby 2002; Shokrollahi 2006; RFC 5053 / RFC 6330; benchmarked against `cberner/raptorq` and `ursoid-tech/nanorq`), unbiased sampling (Bentley–Floyd 1987; Lemire 2019), `M4RI` (Arlazarov et al. 1970; Bard 2006/2009; Albrecht–Bard–Hart 2010), Krylov & finite-field algebra (Wiedemann 1986; Coppersmith 1994; Montgomery 1987), SipHash-2-4 (Aumasson–Bernstein 2012), and Wirehair V1/V2.
