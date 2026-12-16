# Wirehair V3 — Fast, Rateless Erasure Coding in C/C++

**Wirehair V3 (`WIREHAIR_3.0`)** recovers lost packets without asking the sender to retransmit specific data. Split any message into $`K`$ packets, send the original ("systematic", `id < K`) packets plus as many freshly generated repair packets (`id >= K`) as the link needs, and any receiver that collects enough distinct packets reconstructs the exact original bytes in arbitrary arrival order.

Unlike fixed-rate Reed–Solomon codes that lock you into a preset parity ratio, Wirehair is a **rateless fountain code**: the sender can generate repair packets on demand across 32-bit packet IDs (`K = 2` to `262,144` packets per block, packet size `S = 7` bytes to `64 MiB` unpadded). Any $`K`$ distinct packets can be fed to the decoder; across randomized packet draws (and all `96` benchmark configurations), recovery succeeds on **exact $`K`$ packets** over `99.9999%` of the time, and if a rare draw lacks rank by $`\Delta`$ equations, feeding $`\Delta`$ additional independent repair packets finishes recovery cleanly.

- **Faster end-to-end than Wirehair V2 & V1 (`K = 64–60,000`, `1T`, `S = 1,408 B`):** `1.75×–2.35×` faster one-shot cold encode (`2.33×–4.33×` with warm plan reuse) and `1.92×–2.88×` faster full end-to-end decode vs. V2 (`2.51×–4.10×` vs. V1), plus `2.20×–3.63×` solve-only `try_decode` vs. V2.
- **Multi-core throughput (`8T` / `63T`):** Reaches **`52.95 GB/s`** warm encode (`8T`, `K = 4,096`, `S = 1,408 B`), **`21.52 GB/s`** full end-to-end bulk decode (`41.50 GB/s` solve-only, `8T`, `S = 65,536 B`), and **`176.80 GB/s`** batch repair emission (`8T`, `K = 4,096`, `S = 1,408 B`, repair bytes emitted).
- **4.1× larger block capacity:** Continuous coverage from `K = 2` to **`262,144` packets** (`369 MB` messages at `1,408 B` UDP MTU, or multi-GB objects at `64 KiB` block size) — `4.096×` above V1/V2's `64,000`-packet limit.
- **Zero hot-path allocations & bounded live RAM:** Caller-owned 64-byte-aligned arenas (`hot_alloc = 0`), zero-copy decode directly into your output buffer with **`< 10%` overhead (`1.082×–1.094×`)** for `1T` `S = 1,408 B` at `K >= 4,096` (`32` extra repair slots) and **`1.004×–1.037×`** for `1T` bulk `S = 65,536 B` at `K = 1,024–16,384`.
- **Portable runtime ISA dispatch:** 6 dedicated SIMD backends (`AVX-512+GFNI`, `AVX-512`, `AVX2+GFNI`, `AVX2`, `SSSE3`, baseline `ARMv8.0-A NEON`) plus 1 portable `Scalar` fallback, built with `-fno-exceptions -fno-rtti`.
- **100% backwards-compatible `WIREHAIR_2.0` ABI:** All `53` `WIREHAIR_2.0` ABI exports (across `<wirehair/wirehair.h>`, `<wirehair/wirehair_k6.h>`, and `<wirehair/wirehair_small.h>`) remain untouched alongside the `20` new `<wirehair/wirehair_v3.h>` exports.

---

## Performance at a Glance

Measured on an **AMD Ryzen Threadripper 9980X** (`AVX-512+GFNI`, `50%` probabilistic systematic drops + sequential repairs, verified byte-for-byte with `0` hot-path heap allocations and `0` extra packets across all `96` tested configurations):

### Single-Thread Throughput vs. Wirehair V2 & V1 (`S = 1,408 B` UDP MTU, `50%` Loss)

Primary speedup columns compare **apples-to-apples** one-shot **Cold Encode** and **Full End-to-End Decode** against Wirehair V2 over the shared `K = 64–60,000` range; **Warm Encode** (reused descriptor plan) and **Solve-Only `try_decode`** are reported alongside them.

| Packets ($`K`$) | Message Size | V3 Encode (Cold / Warm) | V2 Encode | V1 Encode | V3 Cold vs V2 | V3 Decode (Full / `try`) | V2 Decode | V1 Decode | V3 Full vs V2 | 1T Zero-Copy RAM |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `64` | `90 KB` | **4.28** / 7.89 GB/s | 1.82 GB/s | 3.57 GB/s | **2.35×** *(4.33× warm)* | **3.70** / 4.06 GB/s | 1.52 GB/s | 0.99 GB/s | **2.43×** *(2.66× try)* | `1.871×` |
| `256` | `360 KB` | **5.26** / 9.20 GB/s | 2.23 GB/s | 4.15 GB/s | **2.35×** *(4.12× warm)* | **4.17** / 4.57 GB/s | 2.08 GB/s | 1.66 GB/s | **2.01×** *(2.20× try)* | `1.280×` |
| `1,024` | `1.44 MB` | **5.09** / 8.91 GB/s | 2.19 GB/s | 2.79 GB/s | **2.32×** *(4.07× warm)* | **4.87** / 5.42 GB/s | 2.07 GB/s | 1.42 GB/s | **2.35×** *(2.62× try)* | `1.125×` |
| `4,096` | `5.77 MB` | **3.94** / 6.84 GB/s | 1.96 GB/s | 2.26 GB/s | **2.01×** *(3.49× warm)* | **3.99** / 4.90 GB/s | 1.80 GB/s | 1.24 GB/s | **2.21×** *(2.72× try)* | **`1.090×`** |
| `16,384` | `23.1 MB` | **2.51** / 3.33 GB/s | 1.43 GB/s | 1.33 GB/s | **1.75×** *(2.33× warm)* | **2.22** / 2.96 GB/s | 1.16 GB/s | 0.78 GB/s | **1.92×** *(2.56× try)* | **`1.085×`** |
| `60,000` | `84.5 MB` | **1.77** / 2.19 GB/s | 0.80 GB/s | 0.64 GB/s | **2.20×** *(2.73× warm)* | **1.81** / 2.28 GB/s | 0.63 GB/s | 0.44 GB/s | **2.88×** *(3.63× try)* | **`1.082×`** |
| `65,536` | `92.3 MB` | **1.61** / 1.99 GB/s | — | — | — | **1.64** / 2.03 GB/s | — | — | — | **`1.094×`** |
| `262,144` | `369 MB` | **1.08** / 1.38 GB/s | — | — | — | **1.17** / 1.34 GB/s | — | — | — | **`1.094×`** |

*Note: Wirehair V1 and V2 have a maximum of `64,000` blocks (`—` marks sizes above their ceiling; V3 expands capacity by `4.096×` to `262,144`). Decoder RAM ratios reflect 1T zero-copy mode with `32` extra repair slots (`(K*S + arena_bytes) / M`).*

![Wirehair V3 1T Encode and Decode Throughput vs V2 and V1](docs/charts/wh3_1t_vs_v1_v2.png)

### Multi-Thread Scaling (`8T` / `63T`) & Bulk Payloads (`S = 65,536 B`, `50%` Loss)

| Workload | Packets ($`K`$) | Message Size | Threads | V3 Encode (Cold / Warm) | V3 Decode (Full / `try`) | Batch Repair Emit | Zero-Copy RAM |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| UDP MTU (`1,408 B`) | `1,024` | `1.44 MB` | `8T` | 13.62 / **51.23 GB/s** | 10.35 / 13.85 GB/s | **120.17 GB/s** | `1.551×` |
| UDP MTU (`1,408 B`) | `4,096` | `5.77 MB` | `8T` | 9.84 / **52.95 GB/s** | 6.56 / **10.06 GB/s** | **176.80 GB/s** | `1.477×` |
| UDP MTU (`1,408 B`) | `16,384` | `23.1 MB` | `63T` | 6.85 / **23.66 GB/s** | 4.20 / 7.66 GB/s | 38.87 GB/s | `2.178×` |
| UDP MTU (`1,408 B`) | `60,000` | `84.5 MB` | `63T` | 5.11 / **15.75 GB/s** | 3.57 / 6.04 GB/s | 21.96 GB/s | `2.148×` |
| UDP MTU (`1,408 B`) | `262,144` | `369 MB` | `63T` | 3.36 / **9.47 GB/s** | 2.43 / 3.41 GB/s | 17.66 GB/s | `1.599×` |
| Bulk (`65,536 B`) | `64` | `4.19 MB` | `8T` | 26.75 / **32.80 GB/s** | **21.52** / **40.60 GB/s** | **68.23 GB/s** | `1.656×` |
| Bulk (`65,536 B`) | `256` | `16.8 MB` | `8T` | 10.48 / 19.88 GB/s | 17.02 / **41.50 GB/s** | 36.45 GB/s | `1.219×` |
| Bulk (`65,536 B`) | `1,024` | `67.1 MB` | `8T` | 11.69 / 12.18 GB/s | 11.07 / **24.42 GB/s** | 18.17 GB/s | **`1.069×`** |
| Bulk (`65,536 B`) | `16,384` | `1.07 GB` | `8T` | 11.92 / 12.27 GB/s | 8.50 / **14.57 GB/s** | 29.43 GB/s | **`1.012×`** |

*Note: Batch Repair Emit reports repair payload bytes generated per second via `wirehair_v3_encoder_emit_repair_batch`. Multi-thread decoders allocate per-worker strip scratch (`1.44×–2.18×` RAM at `K >= 4,096` for `1,408 B` packets, dropping to `1.012×–1.069×` for `65,536 B` bulk objects at `K >= 1,024`).*

![Wirehair V3 Multi-Thread Scaling](docs/charts/wh3_mt_scaling.png)

### Loss-Rate Stability (`10%` to `99%` Loss) & Zero-Copy RAM Overhead

Under `1T` `S = 1,408 B` packet drops (`10%`, `50%`, and `99%` probabilistic systematic loss followed by sequential repair packets), solve-only `try_decode` throughput at **`99%` loss stays at `78.1%–90.6%` of its `10%`-loss speed** across `K = 64–262,144` (and `65.7%` minimum on `S = 65,536 B` at `K = 256`), while `1T` zero-copy decoder arena overhead stays strictly below **`10%`** (`8.2%–9.4%`) for every `K >= 4,096` (`S = 1,408 B`, `32` extra slots) and `0.4%–3.7%` for `S = 65,536 B` (`K = 1,024–16,384`).

![Wirehair V3 Loss-Rate Stability and Zero-Copy RAM Overhead](docs/charts/wh3_loss_and_ram.png)

### Multi-ISA Runtime Dispatch (`K = 4,096`, `S = 1,408 B`, `50%` Loss, `1T`)

Every isolated ISA backend produces **bit-exact identical wire packets**, scaling single-core warm encode by **`5.5×`** and solve-only decode by **`4.1×`** from portable scalar C++20 to `AVX-512+GFNI` (plus baseline `ARMv8.0-A NEON` on ARM64):

| Runtime ISA | Cold Encode | Warm Encode (vs Scalar) | Solve-Only `try_decode` (vs Scalar) | Full Decode |
| :--- | :---: | :---: | :---: | :---: |
| `Scalar` (portable C++20) | 1.10 GB/s | 1.30 GB/s (`1.0×`) | 1.19 GB/s (`1.0×`) | 1.12 GB/s |
| `SSSE3` | 2.32 GB/s | 3.21 GB/s (`2.5×`) | 2.49 GB/s (`2.1×`) | 2.24 GB/s |
| `AVX2` | 3.24 GB/s | 5.13 GB/s (`3.9×`) | 3.69 GB/s (`3.1×`) | 3.14 GB/s |
| `AVX2+GFNI` | 3.63 GB/s | 6.06 GB/s (`4.7×`) | 4.24 GB/s (`3.6×`) | 3.55 GB/s |
| `AVX-512` | 3.72 GB/s | 6.22 GB/s (`4.8×`) | 4.20 GB/s (`3.5×`) | 3.54 GB/s |
| **`AVX-512+GFNI`** | **3.97 GB/s** | **7.09 GB/s (`5.5×`)** | **4.88 GB/s (`4.1×`)** | **4.02 GB/s** |

![Wirehair V3 Multi-ISA Speedup](docs/charts/wh3_isa_speedup.png)

---

## What's New in Wirehair V3

1. **Pure-XOR Speed Finished by a Tiny 64-Bit Carry-Less Solver:** Keeps almost all payload work in pure binary XOR while resolving only `24`, `32`, or `48` dense check rows over 64-bit lanes — eliminating byte-field lookup tables and driving randomized exact-$`K`$ failure rates below one in a million.
2. **4.1× Larger Blocks (`K = 262,144`) & Zero-Allocation Parallel Arenas:** Automatically scales internal 16-bit and 32-bit indices up to `262,144` packets, executes independent 64-byte payload strips across caller-provided thread pools (up to `63` workers), reuses compiled plans across blocks, and decodes zero-copy directly into your output buffer with `0` hot-path heap allocations.
3. **Unpadded Packet Sizes (`S = 7 B .. 64 MiB`) & 6 SIMD Backends:** Sends exact unpadded wire lengths for any block size `>= 7` bytes with zero padding overhead, backed by runtime dispatch across `AVX-512+GFNI`, `AVX-512`, `AVX2+GFNI`, `AVX2`, `SSSE3`, baseline `ARMv8.0-A NEON`, and portable `Scalar`.

---

## Quick Start & Integration

### Prerequisites & Build (CMake 3.15+, C++20 Compiler)

Builds a static library by default (pass `-DBUILD_SHARED_LIBS=ON` for `libwirehair.so` / `.dylib`):

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure
sudo cmake --install build
```

### Link via CMake or `pkg-config`

**CMake:**

```cmake
find_package(wirehair CONFIG REQUIRED)
target_link_libraries(my_app PRIVATE wirehair::wirehair)
```

**`pkg-config` (C99 or C++20):**

```bash
cc  -std=c99   -O3 app.c   $(pkg-config --cflags --libs wirehair) -o app
c++ -std=c++20 -O3 app.cpp $(pkg-config --cflags --libs wirehair) -o app
```

### Complete C99 / C++20 Example (`<wirehair/wirehair_v3.h>`)

Wirehair V3 takes caller-owned **64-byte-aligned arenas** (zero hidden `malloc` calls on hot paths) and supports `2 <= K <= 262,144` blocks of `7 <= S <= 67,108,864` bytes (with `K = ceil(message_bytes / S)`). In zero-copy decode mode, `external_output_buf` must be sized to at least `K * S` bytes so full $`S`$-byte repair blocks can stage in place before final recovery of `message_bytes`:

```c
#include <wirehair/wirehair_v3.h>

#include <limits.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void* alloc_aligned64(size_t bytes, void** raw_out) {
    void* raw = NULL;
    *raw_out = NULL;
    if (bytes > SIZE_MAX - 64u) return NULL;
    raw = malloc(bytes + 64u);
    if (!raw) return NULL;
    *raw_out = raw;
    return (void*)(((uintptr_t)raw + 63u) & ~(uintptr_t)63u);
}

int main(void) {
    const uint64_t message_bytes = 1000000u; /* ~1 MB (partial final block = 320 B) */
    const uint32_t block_bytes   = 1408u;    /* Any 7 <= S <= 67,108,864 B, unpadded */
    const uint32_t seed          = 0x12345678u;
    const uint64_t block_count   = (message_bytes - 1u) / block_bytes + 1u;
    const uint64_t out_buf_bytes = block_count * (uint64_t)block_bytes; /* >= K * S */

    uint8_t* msg = (uint8_t*)malloc((size_t)message_bytes);
    uint8_t* out = (uint8_t*)malloc((size_t)out_buf_bytes);
    void *enc_raw = NULL, *dec_raw = NULL;
    void *enc_arena = NULL, *dec_arena = NULL;
    WirehairV3Encoder* enc = NULL;
    WirehairV3Decoder* dec = NULL;
    WirehairV3Descriptor desc;
    WirehairV3EncoderOptions enc_opts;
    WirehairV3DecoderOptions dec_opts;
    WirehairV3Requirements enc_req, dec_req;
    WirehairV3Result r = WirehairV3_Success;
    uint8_t pkt[1408];
    uint32_t pkt_len = 0u;
    uint64_t rec_len = 0u;
    uint32_t id = 0u;
    int rc = 1;

    if (!msg || !out) goto cleanup;
    for (size_t i = 0; i < (size_t)message_bytes; ++i) {
        msg[i] = (uint8_t)((i * 131u + 17u) & 0xFFu);
    }

    /* 1. Build deterministic 32-byte wire descriptor ("WHV3") shared by sender & receiver */
    /*    Serialize on the wire with wirehair_v3_descriptor_serialize / _validate.         */
    r = wirehair_v3_descriptor_init(&desc, WIREHAIR_V3_PROFILE_DEFAULT,
                                    message_bytes, block_bytes, seed);
    if (r != WirehairV3_Success) goto cleanup;

    /* 2. Query exact 64B-aligned arena sizes (default 16, max 1,024 extra repair slots) */
    memset(&enc_opts, 0, sizeof(enc_opts));
    enc_opts.struct_bytes    = (uint32_t)sizeof(enc_opts);
    enc_opts.options_version = WIREHAIR_V3_API_VERSION;
    enc_opts.source_policy   = WirehairV3Source_BorrowedImmutable;
    enc_opts.isa_override    = WirehairV3Isa_Auto;

    memset(&dec_opts, 0, sizeof(dec_opts));
    dec_opts.struct_bytes          = (uint32_t)sizeof(dec_opts);
    dec_opts.options_version       = WIREHAIR_V3_API_VERSION;
    dec_opts.max_extra_repairs     = 16u;
    dec_opts.external_output_buf   = out;           /* Zero-copy staging & decode */
    dec_opts.external_output_bytes = out_buf_bytes; /* Must be >= K * block_bytes */
    dec_opts.isa_override          = WirehairV3Isa_Auto;

    r = wirehair_v3_encoder_requirements(&desc, &enc_opts, &enc_req);
    if (r != WirehairV3_Success) goto cleanup;
    r = wirehair_v3_decoder_requirements(&desc, &dec_opts, &dec_req);
    if (r != WirehairV3_Success) goto cleanup;

    enc_arena = alloc_aligned64((size_t)enc_req.arena_bytes, &enc_raw);
    dec_arena = alloc_aligned64((size_t)dec_req.arena_bytes, &dec_raw);
    if (!enc_arena || !dec_arena) goto cleanup;

    /* 3. Initialize encoder (compiles & encodes `msg` immediately) and decoder */
    /*    Call wirehair_v3_encoder_encode_block(enc) only to re-encode updated `msg`. */
    r = wirehair_v3_encoder_init(&desc, msg, &enc_opts, enc_arena,
                                 (size_t)enc_req.arena_bytes, &enc);
    if (r != WirehairV3_Success) goto cleanup;
    r = wirehair_v3_decoder_init(&desc, &dec_opts, dec_arena,
                                 (size_t)dec_req.arena_bytes, &dec);
    if (r != WirehairV3_Success) goto cleanup;

    /* 4. Simulate 50% loss: drop every even systematic packet, then stream repairs */
    for (id = 0u; id < UINT32_MAX; ++id) {
        if (id < enc_req.block_count && (id & 1u) == 0u) continue; /* Dropped */

        r = wirehair_v3_encoder_emit_packet(enc, id, pkt, sizeof(pkt), &pkt_len);
        if (r != WirehairV3_Success) goto cleanup;

        r = wirehair_v3_decoder_push_packet(dec, id, pkt, pkt_len);
        if (r == WirehairV3_Success) break;
        if (r != WirehairV3_NeedMore) goto cleanup;
    }
    if (r != WirehairV3_Success) goto cleanup;

    /* 5. Verify exact message recovery (final 320-byte block truncated cleanly) */
    r = wirehair_v3_decoder_recover(dec, out, message_bytes, &rec_len);
    if (r != WirehairV3_Success || rec_len != message_bytes ||
        memcmp(msg, out, (size_t)message_bytes) != 0) {
        goto cleanup;
    }

    printf("Recovered %llu bytes via %s\n",
           (unsigned long long)rec_len,
           wirehair_v3_active_isa_name(WirehairV3Isa_Auto));
    rc = 0;

cleanup:
    if (rc != 0) {
        fprintf(stderr, "Wirehair V3 failed: %s\n", wirehair_v3_result_string(r));
    }
    free(enc_raw);
    free(dec_raw);
    free(msg);
    free(out);
    return rc;
}
```

> [!TIP]
> **Zero-copy sockets, source lifetime & thread pools:**
> - **Direct socket receive:** Call `wirehair_v3_decoder_reserve_slot` to write straight from `recvfrom()` into the decoder arena, then `wirehair_v3_decoder_commit_slot` and `wirehair_v3_decoder_try_decode` (ensure all reserved systematic slots are committed or quiesced before in-place recovery).
> - **Source-buffer ownership:** `WirehairV3Source_PreparedFast` (default) lets you free the source immediately; with `WirehairV3Source_BorrowedImmutable`, call `wirehair_v3_encoder_detach_input(enc)` ($`O(1)`$, `+0 B` extra RAM) before freeing `msg` and continue emitting across available 32-bit packet IDs.
> - **Parallel execution:** Supply a synchronous `parallel_for` callback with `1 <= max_workers <= 63` in `enc_opts.exec` / `dec_opts.exec` (non-null callback with `max_workers == 0` returns `WirehairV3_InvalidInput`). Wirehair creates no background threads of its own and caps active strip workers by strip count (e.g., `22` strips at `S = 1,408 B`).

### Language Bindings (`bindings/`)

Rust, Go, and Python bindings are available under `bindings/`:

| Language | Directory | Package / Module | Quick Test & Demo |
| :--- | :--- | :--- | :--- |
| **Rust** | `bindings/rust/` | `wirehair` (`wirehair-sys` zero-CMake `cc` build) | `cd bindings/rust && cargo test && cargo run --release --example demo` |
| **Go** | `bindings/go/` | `github.com/catid/wirehair/bindings/go` (Go 1.22+, `cgo`) | `cd bindings/go && go generate ./... && go test -race ./... && go run ./cmd/demo` |
| **Python** | `bindings/python/` | `wirehair-v3` (import `wirehair_v3`, Python 3.9+, stdlib `ctypes`) | `python3 -m pip install ./bindings/python && python3 bindings/python/demo.py` |

### Backwards Compatibility (`WIREHAIR_2.0`)

Existing applications using `<wirehair/wirehair.h>`, `<wirehair/wirehair_k6.h>`, or `<wirehair/wirehair_small.h>` continue to compile and link unchanged — all `53` `WIREHAIR_2.0` ABI exports are preserved verbatim in the same library alongside the `20` new `WIREHAIR_3.0` exports.

---

## How Wirehair V3 Works (High-Level Intuition)

A fountain code maps a $`K`$-packet message onto a slightly larger intermediate array $`D`$ so that each repair packet is just a fast binary XOR of a few elements (`5` or `6` in Wirehair V3). The core challenge is solving for $`D`$ quickly while avoiding exact-$`K`$ rank failures.

Wirehair V3 completes that solve in three steps:

1. **Sparse Pure-XOR Peeling & Binary RREF:** A deterministic SipHash-2-4 graph plus lightweight binary LDPC checks peels almost all equations using pure XOR, then eliminates the small inactive residual system over $`\mathbb{F}_2`$ via Method of Four Russians (`M4RI`) Gray-code tables.
2. **Compact `24/32/48`-Row Binary Matrix Pencil over $`\mathbb{F}_{2^{64}}`$:** Only `24`, `32`, or `48` heavy rows use field arithmetic — written as a binary matrix pencil $`A_f \oplus \theta B_f`$ over $`\mathbb{F}_{2^{64}}`$. Compiling that pencil once over $`\mathbb{F}_2`$ into **cyclic Krylov companion chains** converts the core solve on each 64-byte strip into $`c`$ vector-scalar products (random-matrix mean $`\mathbb{E}[c] = 2.00`$, $`\mathbb{P}[c \le 3] = 96.1\%`$, deterministic worst case $`c \le m_c \le 48`$) plus lightweight 1-bit shifts — eliminating dense byte-field tables completely.
3. **Strip-Parallel SIMD Execution & Unpadded `S-TAIL`:** Each 64-byte strip executes independently across caller-supplied workers using `8×8` GFNI (`VGF2P8AFFINEQB`) or 4-bit nibble-LUT (`VPSHUFB`/`VQTBL1Q_U8`) bit-panels. When block length $`S`$ is not a multiple of `8` bytes (`7 <= S <= 64 MiB`), the final `7` or `9–14` bytes execute the identical compiled binary Krylov schedule over a Rabin-verified irreducible extension field $`\mathbb{F}_{2^{56}}\text{..}\mathbb{F}_{2^{112}}`$ — zero wire padding and identical algebraic rank.

For full theorem statements, proofs, bit-level wire specs, and complexity derivations, read **[math.md](math.md)** (~5-minute overview) or dive into the four split chapters at **[math_details.md](math_details.md)**.

---

## Credits, Prior Art & References

Wirehair is created and maintained by **Christopher A. Taylor** (`catid/wirehair`) and released under the **BSD 3-Clause License**.

Wirehair V3 builds on classical coding theory, binary linear algebra, unbiased sampling, and symmetric cryptography while contributing its compact binary matrix-pencil Krylov solver, unpadded `S-TAIL` extension fields, reusable compilation plans, and zero-allocation strip-parallel arena architecture:

- **LT & Fountain Codes:** M. Luby, *"LT Codes,"* *Proc. 43rd IEEE FOCS*, pp. 271–280, 2002.
- **Raptor Codes & Inactivation Decoding:** A. Shokrollahi, *"Raptor Codes,"* *IEEE Transactions on Information Theory*, vol. 52, no. 6, pp. 2551–2567, 2006; M. Luby, A. Shokrollahi, M. Watson, and T. Stockhammer, *RFC 5053* (2007); M. Luby, A. Shokrollahi, M. Watson, T. Stockhammer, and L. Minder, *RFC 6330* (2011).
- **Unbiased Without-Replacement Sampling:** J. Bentley and R. Floyd, *"Programming Pearls: A Sample of Brilliance,"* *Commun. ACM*, 30(9):754–757, 1987; D. Lemire, *"Fast Random Integer Generation in an Interval,"* *ACM Trans. Model. Comput. Simul.*, 29(1):3:1–3:12, 2019.
- **Method of Four Russians (`M4RI`):** V. L. Arlazarov, E. A. Dinic, M. A. Kronrod, and I. A. Faradžev (1970, Four Russians matrix multiplication); G. V. Bard, *"Accelerating Cryptanalysis with the Method of Four Russians"* (2006) & *Algebraic Cryptanalysis* (2009, Gray-code binary elimination); M. Albrecht, G. Bard, and W. Hart, *"Algorithm 898: Efficient Multiplication of Dense Matrices over GF(2),"* *ACM TOMS*, 37(1), 2010.
- **Krylov Algebra & Batch Inversion:** D. H. Wiedemann, *"Solving Sparse Linear Equations over Finite Fields,"* *IEEE TIT*, 32(1):54–62, 1986; D. Coppersmith, *"Solving Homogeneous Linear Equations over GF(2) via Block Wiedemann Algorithm,"* *Math. Comp.*, 62(205):333–350, 1994; P. L. Montgomery, *"Speeding the Pollard and Elliptic Curve Methods of Factorization,"* *Math. Comp.*, 48(177):243–264, 1987; T. Itoh and S. Tsujii, *"A Fast Algorithm for Computing Multiplicative Inverses in GF(2^m) Using Normal Bases,"* *Inf. Comput.*, 78(3):171–177, 1988.
- **Deterministic PRF:** J.-P. Aumasson and D. J. Bernstein, *"SipHash: A Fast Short-Input PRF,"* *INDOCRYPT 2012*, LNCS 7668, pp. 489–508, 2012.
- **Prior Generations:** Original Wirehair V1 and V2 (`catid/wirehair`, Christopher A. Taylor, BSD 3-Clause).
